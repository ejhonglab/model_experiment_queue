#!/usr/bin/env python3
"""E203, what the held-out panels' costs at megamat's falls rest on: the control mixtures read in megamat's units and by
the session's order, at every setting since the stage fit whose class they decide (experiment_priorities.md, E203;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56; the planner's text in
notes/E203_entry_planner.md; moved in and claimed by viki 2026-12-21 21:17; code by viki's Opus code subagent).

No simulation, no fit and no search: the recordings and the saved runs only; no class, reading, bar or yardstick of
record changes. Reused unchanged: E137's readings, units, trial noise and model reader (`experiments.E137_heldout_readings`:
`reading_population`, `fly_reference`, `read_model_panel`, `_rise`), the record's reader of a held-out panel (E136's
`score_panels` path: kcq.stage_readings' `read_run` at E136's seed index, E134's `fly_side_read`), E143's resample
arithmetic (`boot_weights`, `side_from_tables`, `side_errors`) on E143's draws as E201 used them, E182's and E201's
loaders of the settings' saved runs, E168's allowance (`with_allowance`, `flies_range`), E197's entry arithmetic
(`entry_stage_errors`), E181's and E198's registrations and classes of record.

Definitions (the entry's, under the rulings of notes/E203_rulings.md, planned by a Fable subagent, claude-fable-5-2,
spawned from viki 2026-12-21 21:47; their block "Definitions and outcomes under the rulings", WITH_RULINGS_BLOCK, holds
where it differs from the entry; all fixed in the final experiments/E203_lock.json before any error under a reading
other than the one of record is read; OPEN_POINTS with RULINGS):
- the settings (`select_settings`, RULED_SETTINGS): 29 of the stage fit (E136), the ladder and cells read with it
  (E139, E174), the line at the flies' pulses (E175 to E178, E181, E198) and the per-glomerulus settings read on the
  panels (E192, E193, E195) with saved control-mixture runs on all eight wirings whose class of record names the
  control mixtures as paying, as a near-tie 'worse' or as kept by a hold (`cmix_role`), with the family and the fitted
  model at each pulse; 26 classed, the three of UNCLASSED references only; settings with the same runs read once;
  NOT_READ the experiments whose classes name the control mixtures and are not read;
- the readings (READINGS): of record 'as_uploaded' (each stimulus's first block, Remy's session z; the model on the
  record's path, no trial noise, `record_pops`); "in megamat's units" 'components_first_block' in 'noise' (E137's, with
  the flies' trial noise); beside 'as_uploaded_noise' (E137's own as-uploaded reading, with the trial noise),
  'first_presentations', 'components_second_block', 'components_both_blocks'; the every-view error under GUARD_READINGS
  beside, in no class and no letter;
- the model's side (`e137_pops`): as E137 reads a model under each reading (that reading's curve, criterion and trial
  noise, E137's `read_model_panel`); at the flies' pulses the somata as the runs' spike counts (E175's reading);
- the spread (`spread_of`): per reading and pulse, the SD of the family's error over its eight wirings;
- each setting against its reference of record (`reference_of_record`: the fitted model at the same pulse for the five
  of RULED_FITTED_REFERENCE, else the family), the change from the family beside;
- "worse" (`is_worse`): above the reference's by more than the spread, on T and on the eight wirings; the classes
  (`class_pair`): "returns", "turns", a near-tie, "pays in megamat's units only", "not worse under either reading", a
  hold returning or turning by megamat's units alone; "firmly" (`firmness`): on CLASS_SHARE (0.8) or more of E201's
  resamples of the panel's four flies, "at the threshold" within AT_THRESHOLD of it;
- "the two units order the settings alike" (`order_record`): Spearman's ρ of the settings' mean changes over T from the
  family at ORDER_LEVEL (0.8) or more at each pulse; the pooled ρ and the eight wirings' beside;
- leads, named as such (rule 4; part E): one stimulus's two strength entries put at the values of the setting's
  reference of record (E197's arithmetic, `entry_costs`); the five components alone and the three dilutions alone
  (`subpanel_errors`); the mixtures over the components and the rise, with E168's allowance (`rise_rows`).

Design (CLI `--part`):
- step0 (no error read): the candidates' classes of record and the inventory of their saved control-mixture runs on
  the eight wirings (every run loaded once for its files' digest), the settings by the filter as ruled with their
  references and `classed`; it stops unless it gives the rulings' 29; results/E203_guard_readings/
  step0_candidates.csv, step0_inventory.csv, step0_settings.csv, step0.json;
- survey (step 0, beside; no run loaded, no error read): every experiment since the stage fit with saved mixture runs
  in the archive, its settings on the eight wirings and its class records naming the control mixtures
  (step0_scope_survey.csv; OPEN_POINTS scope);
- lock: experiments/E203_lock.json and results/E203_guard_readings/lock.json, the same bytes, final under the rulings;
  commit the copy before step I;
- stepI (under the final lock): the identities in three tiers (STOP_RULE; step_i.json, step_i.csv): tier 1 failing is
  (z), tier 2 failing stops before part M for a ruling with no letter, tier 3 leaves a setting unclassed;
- m: per setting, wiring and reading the error, its change from its reference of record and from the family, its class
  and its share and firmness over the resamples; the order of the settings per pulse; the every-view error beside
  (part_m.csv, part_m_classes.csv, part_m_order.json, part_m_guard.csv);
- e: the leads (part_e_entries.csv, part_e_subpanels.csv, part_e_rise.csv, part_e.json);
- score: the letters (score.json): the first of (z), (a), (b), (c) that applies, (d) to (h) beside, "with (b)".

Parts A and V (experiments/E203_other_panels.py; disco's Opus, from this module and the lock). That module provides
`part_a(lock, log=print) -> pd.DataFrame` and `part_v(lock, log=print) -> pd.DataFrame`, writing
results/E203_guard_readings/part_a.csv and part_v.csv through this module's `write_csv`, one row per (setting, panel,
condition, wiring) with the columns OTHER_PANEL_COLUMNS: the APL16 somata on the 13 odors at matched concentrations
(APL16_MATCHED_ODORS; with APL on and off) and validation2's sets i and j on their own odors, a scale per fly (E199's
reader), for SETTINGS_3141 against the family at the flies' pulses, each panel with its own spread (`spread_of` over the
family's eight wirings). It uses from here: `require_lock`, `settings_at_3141`, `setting_by_name`, `load_setting_run`,
`spread_of`, `compare`, `is_worse`, `firmly`, `results_dir`, `write_csv`, T_WIRINGS, ALL_WIRINGS. The score reads both
files through `other_panels_rows` and `other_panel_letters`: (f) the APL16 somata's cost does not return on the 13
matched odors (a setting worse as uploaded on 'apl16/apl16/on' or '/off' of record and not `is_worse` on the matched
odors), (g) validation2's cost returns on neither set i nor set j (worse of record, both sets read, `is_worse` on
neither; one set worse a near-tie, listed); `keeps_every_panel` reads "with (b)" from them and the every-view error.

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no
class of record changes; only Pratyush's hemibrain (the family's eight wirings); Remy's processed data without the
bouton fly 2022-10-21 fly02 (E134's lock); Remy's per-trial mixture files as E137's lock holds them; only Yang's
processed products; the mixtures read, never in a loss.

Concentrations: megamat at 10^-3; the control mixtures' components as uploaded (2h at 10^-5, fur at 10^-4 among them).
Part A reads the APL16 somata without paa, euc and -aPine, whose model input is the ORN data within 1 log10 unit of the
flies' concentrations (H.APPROX_CONC_NOTE); every other APL16 number involves them.

Usage (from the repository root, with -m; a few threads, under nice):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_guard_readings --part step0
    ./venv/bin/python -u -m experiments.E203_guard_readings --part lock     # then commit the copy
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_guard_readings \\
        --part stepI|m|e|score
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E203_guard_readings'
SCRIPT = 'experiments/E203_guard_readings.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E203_lock.json'
CANONICAL_NAME = "what the held-out panels' costs at megamat's falls rest on"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56'
PLAN_NOTE = 'notes/E203_entry_planner.md'
ENTRY = ("experiment_priorities.md item E203 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved in by viki "
         "2026-12-21 21:17 as last, under the idle-host rule; claimed by viki 2026-12-21 21:17)")
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

E134 = 'E134_population_baseline'
E136 = 'E136_stage_population_fit'
E137 = 'E137_heldout_readings'
E139 = 'E139_normalization_ladder'
E143 = 'E143_megamat_fly_sampling'
E168 = 'E168_mixture_dilution_rise'
E174 = 'E174_pn_gain_ladder'
E175 = 'E175_flies_pulse_stages'
E176 = 'E176_threshold_accommodation'
E177 = 'E177_bouton_depletion_pulses'
E178 = 'E178_additive_term_pulses'
E181 = 'E181_bound_and_depletion_terms'
E182 = 'E182_pulse_classes_fly_sampling'
E192 = 'E192_fitted_gains_panels'
E193 = 'E193_pooled_glomerulus_gains'
E195 = 'E195_apl_drive_stages'
E197 = 'E197_gate_room'
E198 = 'E198_pulse_bar_panels'
E199 = 'E199_spike_drive_refit'
E201 = 'E201_pulse_falls_fly_sampling'

FLIES, HALF = 'flies', 'half'
PULSES: Tuple[str, ...] = (FLIES, HALF)
SUFFIX: Dict[str, str] = {FLIES: 'flies', HALF: '0.5s'}
PULSE_SECONDS: Dict[str, float] = {FLIES: 3.0, HALF: 0.5}
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
INPUT = 'mixtures'
CMIX = 'cmix'
CMIX_KEY = 'mixtures/cmix/on'
CMIX_POP_KEY = ('kc_soma', 'cmix', 'on')
CMIX_COMPONENTS: Tuple[str, ...] = ('ms', 'va', 'fur', '2h', '1o3ol')
CMIX_DILUTIONS: Tuple[str, ...] = ('cmix-2', 'cmix-1', 'cmix0')
VIEWS: Tuple[str, ...] = ('strength',)          # the measure in force (strength by odor)

# the readings (E137's names): of record, in megamat's units, and beside; 'as_uploaded_noise' is E137's own as-uploaded
# reading (session z, with the flies' trial noise on the model), beside, in no class and no letter (the rulings, 6)
READING_OF_RECORD = 'as_uploaded'
READING_MEGAMAT = 'components_first_block'
READING_UPLOADED_NOISE = 'as_uploaded_noise'
READINGS_BESIDE: Tuple[str, ...] = (READING_UPLOADED_NOISE, 'first_presentations', 'components_second_block',
                                    'components_both_blocks')
READINGS: Tuple[str, ...] = (READING_OF_RECORD, READING_MEGAMAT) + READINGS_BESIDE
# each reading's units (E137's PRIMARY_UNITS; the as-uploaded reading with noise in session z)
READING_UNITS: Dict[str, str] = {READING_OF_RECORD: 'z', READING_MEGAMAT: 'noise', READING_UPLOADED_NOISE: 'z',
                                 **{r: 'noise' for r in READINGS_BESIDE[1:]}}
# each reading's name in E137 (its readings, units and trial noise)
E137_NAME: Dict[str, str] = {r: ('as_uploaded' if r == READING_UPLOADED_NOISE else r) for r in READINGS}
# the every-view error (the guard of E136's classify) is read beside under these two (the rulings, 14)
GUARD_READINGS: Tuple[str, ...] = (READING_OF_RECORD, READING_MEGAMAT)
# the model's side of the reading of record (OPEN_POINTS model_side_of_record): the record's path, no trial noise
RECORD_PATH = 'record'

MAX_SETTINGS = 30
CLASS_SHARE = 0.8          # "firmly": on 0.8 or more of E201's resamples of the panel's four flies
AT_THRESHOLD = 0.025       # a share within 0.025 of 0.8 is 'at the threshold' (E182's rule; the rulings, firmness)
ORDER_LEVEL = 0.8          # "the two units order the settings alike": Spearman's rho at 0.8 or more (rule 2)
IDENTITY_TOL = 0.0005      # step I: E181's and E198's control-mixture errors on every wiring
E201_SHARE_TOL = 0.005     # step I: E201's shares (E201's STEP0_TOL, E182's SHARE_TOL)
E137_TOL = 0.0005          # step I: E137's family values in megamat's units (OPEN_POINTS e137_identity)
SPREAD_TOL = 0.0005        # step I, tier 1: the two spreads of record (the rulings, 10)
N_BOOT, BOOT_SEED = 1000, 0  # E143's resamples (E201's), checked against E143's lock

# the rulings (notes/E203_rulings.md; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 21:47)
RULINGS_NOTE = 'notes/E203_rulings.md'
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 21:47'
# the 29 settings of the rulings' section 3, in its order (step 0 must give them, or it stops)
RULED_SETTINGS: Tuple[str, ...] = (
    'family@flies', 'fitted@flies', 'calyx1000-a500t@flies', 'calyx1000-kk0-a500t@flies', 'calyx1000-dep0.01@flies',
    'calyx1000-dep0.03@flies', 'fitted-dep0.01@flies', 'BK-a3141-g1@flies', 'fitted-dep0.02@flies',
    'fitted-dep0.01-ceil3@flies', 'fitted-dep0.01-a500t@flies', 'BK-a3141-g1-dep0.01@flies', 'BK-a3141-g1-dep0.03@flies',
    'BK-a3141-g1-a500t@flies',
    'family@0.5s', 'fitted@0.5s', 'F_inhadd3141@0.5s', 'B_inhadd314@0.5s', 'A0_inhadd314@0.5s', 'BK_a1000_g1@0.5s',
    'calyx1000-dep0.01@0.5s', 'calyx1000-dep0.03@0.5s', 'fitted-dep0.01-ceil3@0.5s',
    'A1-E190f-aplbouton-s2-free-x0p5@0.5s', 'F-E193f-Pb-s1-free-x2@0.5s', 'F-E193f-Pbk-s2-free-x0p5@0.5s',
    'F-E193f-Pbk-s1-ridge-x2@0.5s', 'A1-E193f-Pb-s1-free-x2@0.5s', 'A1-Sb@0.5s')
# the five settings classed against the fitted model at the same pulse (the rulings, 13); the others against the family
RULED_FITTED_REFERENCE: Tuple[str, ...] = ('calyx1000-a500t@flies', 'calyx1000-kk0-a500t@flies',
                                           'A1-E190f-aplbouton-s2-free-x0p5@0.5s', 'A1-E193f-Pb-s1-free-x2@0.5s',
                                           'A1-Sb@0.5s')
# the references only, unclassed (the rulings, 20): the family at each pulse, the fitted model at the flies' pulses
UNCLASSED: Tuple[str, ...] = ('family@flies', 'fitted@flies', 'family@0.5s')
# the experiments whose classes name the control mixtures and whose settings are not read (the rulings, 1)
NOT_READ: Tuple[str, ...] = ('E141', 'E142', 'E144', 'E145', 'E149', 'E161', 'E163', 'E167', 'E171')
# step I, tier 2: the settings E136, E139 and E174 scored against the components' second block (score_panels_e137.csv)
SECOND_BLOCK_OF_RECORD: Dict[str, Tuple[str, str]] = {
    'fitted@0.5s': (E136, 'A1'), 'F_inhadd3141@0.5s': (E139, 'F_inhadd3141'), 'B_inhadd314@0.5s': (E139, 'B_inhadd314'),
    'A0_inhadd314@0.5s': (E139, 'A0_inhadd314'), 'BK_a1000_g1@0.5s': (E174, 'BK_a1000_g1')}
SECOND_BLOCK_FILES: Dict[str, str] = {E136: 'measure_strength/score_panels_e137.csv',
                                      E139: 'score_panels_e137.csv', E174: 'score_panels_e137.csv'}
# E192's pairs' rows in its writeup_panels.csv (its class file holds no change of the control mixtures)
E192_WRITEUP: Dict[str, Tuple[str, str]] = {'B at A1': ('A1-B', 'A1-base'), 'B at F': ('F-B', 'family'),
                                            'J at A1': ('A1-J', 'A1-base'), 'J at F': ('F-J', 'family')}

CELL = 'BK-a3141-g1'
# step I: E201's three shares of the control mixtures worse than the family's (its panel_costs.csv, strength)
E201_SHARES: Dict[str, float] = {f'{CELL}-dep0.01@flies': 0.945, f'{CELL}-dep0.03@flies': 0.872,
                                 f'{CELL}-a500t@flies': 1.000}
# step I: E137's family values in megamat's units, as the planner quotes them (E137's rescore_scores.csv, the family as
# fitted, with the trial noise, the mean over the eight wirings); every wiring of both of E137's groups is checked
E137_FAMILY: Dict[str, float] = {'components_first_block': 0.45, 'components_second_block': 0.32}
# parts A and V: the four settings at 3141
SETTINGS_3141: Tuple[str, ...] = (f'{CELL}@flies', f'{CELL}-dep0.01@flies', f'{CELL}-dep0.03@flies',
                                  f'{CELL}-a500t@flies')
DEPLETION_003 = f'{CELL}-dep0.03@flies'
OUTCOME_E_SETTINGS: Tuple[str, ...] = (f'{CELL}-dep0.01@flies', f'{CELL}-a500t@flies')
APL16_UNMATCHED: Tuple[str, ...] = ('paa', 'euc', '-aPine')
APL16_MATCHED_ODORS: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol',
                                        'ms', 'B-myr')
OTHER_PANEL_COLUMNS: Tuple[str, ...] = ('part', 'setting', 'pulse', 'panel', 'condition', 'odors', 'wiring', 'error',
                                        'family_error', 'change', 'spread', 'of_record_worse')

# the classes (the entry's words)
WORSE, NOT_WORSE = 'worse', 'not worse'
RETURNS, TURNS, NEAR_TIE = 'returns', 'turns', 'near-tie'
NOT_PAYING = 'not worse under either reading'
PAYS_MEGAMAT_ONLY = "pays in megamat's units only"      # the rulings, 20: not worse as uploaded, worse in megamat's
# the classes (a) accepts (the rulings' section 5)
A_CLASSES: Tuple[str, ...] = (RETURNS, NOT_PAYING)
# the firmness words (the rulings, firmness)
FIRM, AT_THE_THRESHOLD, NOT_FIRM = 'firm', 'at the threshold', 'not firm'
# the roles of the control mixtures in a class of record (`cmix_role`)
PAYS, NEAR_TIE_ROLE, KEPT = 'pays', 'near-tie', 'kept by a hold'
REFERENCE = 'reference'
ROLES: Tuple[str, ...] = (PAYS, NEAR_TIE_ROLE, KEPT)
# classes of record that hold (the control mixtures keep them where read and not worse)
HOLD_CLASSES: Tuple[str, ...] = ('holds', 'stands in')
# classes with no class (reasons: a bound, a band, the permuted control); OPEN_POINTS no_class
NO_CLASS: Tuple[str, ...] = ('no class', 'no class: a hold fails')

# the outcomes under the rulings (their section 5, which holds where it differs from the entry)
OUTCOMES: Dict[str, str] = {
    'z': 'An identity of the entry fails (1 in 12). It stops.',
    'a': ("The guard returns among the settings read (1 in 4): each of the 26 classes is \"returns\" or \"not worse "
          "under either reading\", and the two units order the settings alike at each pulse."),
    'b': ("The largest fall's class turns (1 in 6): at the depletion at 0.03 at the cell the control mixtures are worse "
          "as uploaded and not above the family's in megamat's units. Written \"firm\" on 0.8 or more of the "
          "resamples, \"at the threshold\" within 0.025 of it, else \"not firm\"."),
    'c': 'Neither (1 in 2).',
    'd': ("One stimulus's entries carry the depletion at 0.03's cost (1 in 3): put at the family's values, they take its "
          "change on T within the spread, as uploaded."),
    'e': "At the depletion at 0.01 or at accommodation the control mixtures' cost turns (1 in 3).",
    'f': ("Their cost at the APL16 somata does not return on the 13 matched odors (1 in 5), on the 13 odors scored; "
          "the curve of record is set on all 16."),
    'g': 'Their cost at validation2 returns on neither set i nor set j (1 in 4).',
    'h': ("Another class among the settings read turns, or pays in megamat's units only (1 in 2): any classed setting "
          "but the three of (b) and (e), the cell at 3141 included."),
}
WITH_B = ("With (b): to Tom and Yang as the entry says, with the as-uploaded reading with trial noise beside it. \"Keeps "
          "every panel\" only where the depletion at 0.03 is not worse on the 13 matched odors, on sets i and j, and on "
          "the every-view error in megamat's units. A (b) that is not firm goes as a near-tie.")
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE_OUTCOMES: Tuple[str, ...] = ('d', 'e', 'f', 'g', 'h')
STOP_RULE = ("step I in three tiers (the rulings, section 6): tier 1, the entry's (E181's and E198's errors on every "
             "wiring within IDENTITY_TOL with the two spreads of record within SPREAD_TOL; E201's three shares within "
             "E201_SHARE_TOL; E137's family values, both groups, first and second block, every wiring, within "
             "E137_TOL): a failure is outcome (z), and it stops; tier 2, added (E137's reader as uploaded without "
             "noise against the record's path at both pulses; E137's as-uploaded family values with noise, both groups, "
             "every wiring; the second-block errors of fitted@0.5s, F_inhadd3141, B_inhadd314, A0_inhadd314 and "
             "BK_a1000_g1 against E136's, E139's and E174's score_panels_e137.csv), each within 0.0005: a failure stops "
             "before part M for a planner's ruling, with no letter; tier 3, soft (every other classed setting's "
             "as-uploaded change against its reference of record returns its class file's within 0.0005): a setting "
             "that fails is listed and not classed, and (a) is then not given")
STEP_I_TIERS: Dict[int, str] = {1: 'the entry\'s identities: a failure is (z)',
                                2: "added identities: a failure stops before part M for a planner's ruling, no letter",
                                3: 'soft: a setting that fails is listed and not classed; (a) is then not given'}
HOLDS: Tuple[str, ...] = (
    'no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no class, reading, bar or '
    'yardstick of record changes',
    'the mixtures are read, never in a loss; no held-out panel enters a fit',
    "Remy's processed data only (her per-trial respvec files as E137's lock holds them), without the bouton fly "
    "2022-10-21 fly02 (E134's lock); only Yang's processed products; only Pratyush's hemibrain (the family's eight "
    'wirings); no connectome table',
)


# ---------------------------------------------------------------------------
# the candidates

@dataclass(frozen=True)
class Setting:
    """One setting read on the control mixtures.

    Attributes:
        name: '<arm>@flies' or '<arm>@0.5s' (E182's and E201's names where they have one).
        pulse: FLIES or HALF.
        source: the experiment whose class of record the setting has (E134 for the family at 0.5 s).
        arm: its name in the source's runs.
        loader: how its saved runs are found: 'e201' (E201's `load_setting_run` of the name), 'e182' (E182's), 'e136'
            (E136's `load_read` of the registered name `arm`), or 'E192' / 'E193' / 'E195' (that module's `load_run` of
            '<arm>_mixtures_<wiring>').
        role: how its class of record names the control mixtures (`cmix_role`: 'pays', 'near-tie', 'kept by a hold'),
            '' in CANDIDATES (step 0 reads it from the class files; `settings_from_lock` fills it from the lock).
        cls: its class of record, in words ('' in CANDIDATES; filled likewise).
        source_file: the file its class of record is read from ('' in CANDIDATES; filled likewise).
        extra: other (key, value) pairs (the stub's field, kept for parts A and V's callers).
        record: where its class of record is: (class source, key) for `class_record`; ('', '') for none.
        group: what it belongs to, in words.
    """
    name: str
    pulse: str
    source: str
    arm: str
    loader: str
    role: str = ''
    cls: str = ''
    source_file: str = ''
    extra: Tuple[Tuple[str, str], ...] = ()
    record: Tuple[str, str] = ('', '')
    group: str = ''


def _fl(arm: str, source: str, loader: str, record: Tuple[str, str], group: str, name: str = '') -> Setting:
    return Setting(name or f'{arm}@flies', FLIES, source, arm, loader, record=record, group=group)


def _hf(name: str, source: str, arm: str, loader: str, record: Tuple[str, str], group: str) -> Setting:
    return Setting(f'{name}@0.5s', HALF, source, arm, loader, record=record, group=group)


# the class files of record (`class_record`): per source, the file
CLASS_FILES: Dict[str, Tuple[str, str]] = {
    'E136': (E136, 'measure_strength/classes.json'), 'E139': (E139, 'classes.json'), 'E174': (E174, 'classes.json'),
    'E175': (E175, 'classes.json'), 'E176': (E176, 'classes.json'), 'E177': (E177, 'classes.json'),
    'E178': (E178, 'classes.json'), 'E181': (E181, 'classes.json'), 'E192': (E192, 'score.json'),
    'E193': (E193, 'score.json'), 'E195': (E195, 'score.json'), 'E198': (E198, 'score.json'),
}
# E192's pairs by their letters' names
E192_PAIRS: Dict[str, str] = {'B at A1': 'A1-E190f-aplbouton-s2-free-x0p5', 'B at F': 'F-E190f-aplbouton-s2-free-x0p5',
                              'J at A1': 'A1-E190f-joint-s3-free-x0p5', 'J at F': 'F-E190f-joint-s3-free-x0p5'}

CANDIDATES: Tuple[Setting, ...] = (
    # the references at the flies' pulses (E175's bases)
    _fl('family', 'E175', 'e182', ('', ''), 'the family at the pulse (reference)'),
    _fl('fitted', 'E175', 'e182', ('E175', 'classes/fitted/fall'), 'the fitted model at the pulse (reference)'),
    # E175's part P, E176's step 2, E177's part A, E178's part P cells, E181's step 2, E198's part P
    _fl('calyx1000', 'E175', 'e182', ('E175', 'classes/calyx1000/fall'), "E175's bases"),
    _fl('calyx1000-a500t', 'E176', 'e182', ('E176', 'step2/calyx1000-a500t'), "E176's step 2"),
    _fl('calyx1000-kk0-a500t', 'E176', 'e182', ('E176', 'step2/calyx1000-kk0-a500t'), "E176's step 2"),
    _fl('calyx1000-dep0.01', 'E177', 'e182', ('E177', 'classes/flies/calyx1000-dep0.01/e139'), "E177's part A"),
    _fl('calyx1000-dep0.03', 'E177', 'e182', ('E177', 'classes/flies/calyx1000-dep0.03/e139'), "E177's part A"),
    _fl('fitted-dep0.01', 'E177', 'e182', ('E177', 'classes/flies/fitted-dep0.01/e139'), "E177's part A"),
    _fl('BK-a3141-g0p36', 'E178', 'e182', ('E178', 'classes/BK_a3141_g0p36/e139'), "E178's cells"),
    _fl(CELL, 'E178', 'e182', ('E178', 'classes/BK_a3141_g1/e139'), "E178's cells"),
    _fl('fitted-dep0.02', 'E181', 'e201', ('E181', 'classes/flies/fitted-dep0.02/e139'), "E181's arms"),
    _fl('fitted-dep0.01-ceil3', 'E181', 'e201', ('E181', 'classes/flies/fitted-dep0.01-ceil3/e139'), "E181's arms"),
    _fl('fitted-dep0.01-a500t', 'E181', 'e201', ('E181', 'classes/flies/fitted-dep0.01-a500t/e139'), "E181's arms"),
    _fl(f'{CELL}-dep0.01', 'E181', 'e201', ('E181', f'classes/flies/{CELL}-dep0.01/e139'), "E181's arms at 3141"),
    _fl(f'{CELL}-dep0.03', 'E181', 'e201', ('E181', f'classes/flies/{CELL}-dep0.03/e139'), "E181's arms at 3141"),
    _fl(f'{CELL}-a500t', 'E198', 'e201', ('E198', 'part_p/record/e139'), "E198's part P at 3141"),
    # the references at 0.5 s (E134's family held; E136's A1)
    _hf('family', 'E134', 'family', 'e182', ('', ''), 'the family at the pulse (reference)'),
    _hf('fitted', 'E136', 'A1', 'e182', ('E136', 'classes/A1'), 'the fitted model at the pulse (reference)'),
    # the stage fit's arms (E136)
    _hf('A0', 'E136', 'A0', 'e136', ('E136', 'classes/A0'), "E136's arms"),
    _hf('A2', 'E136', 'A2', 'e136', ('E136', 'classes/A2'), "E136's arms"),
    _hf('A3', 'E136', 'A3', 'e136', ('E136', 'classes/A3'), "E136's arms"),
    _hf('A4', 'E136', 'A4', 'e136', ('E136', 'classes/A4'), "E136's arms"),
    # E139's ladder (F_inhadd1000 is E182's 'calyx1000@0.5s')
    _hf('F_inhadd100', 'E139', 'F_inhadd100', 'e136', ('E139', 'classes/F_inhadd100'), "E139's ladder"),
    _hf('F_inhadd314', 'E139', 'F_inhadd314', 'e136', ('E139', 'classes/F_inhadd314'), "E139's ladder"),
    _hf('calyx1000', 'E139', 'F_inhadd1000', 'e182', ('E139', 'classes/F_inhadd1000'), "E139's ladder"),
    _hf('F_inhadd3141', 'E139', 'F_inhadd3141', 'e136', ('E139', 'classes/F_inhadd3141'), "E139's ladder"),
    _hf('B_inhadd314', 'E139', 'B_inhadd314', 'e136', ('E139', 'classes/B_inhadd314'), "E139's ladder"),
    _hf('B_inhadd1000', 'E139', 'B_inhadd1000', 'e136', ('E139', 'classes/B_inhadd1000'), "E139's ladder"),
    _hf('K_inhadd1000', 'E139', 'K_inhadd1000', 'e136', ('E139', 'classes/K_inhadd1000'), "E139's ladder"),
    _hf('A0_inhadd314', 'E139', 'A0_inhadd314', 'e136', ('E139', 'classes/A0_inhadd314'), "E139's step 3"),
    # E174's cells read on the held-out panels
    _hf('F_a1000_g1', 'E174', 'F_a1000_g1', 'e136', ('E174', 'classes/F_a1000_g1'), "E174's cells"),
    _hf('BK_a1000_g0p36', 'E174', 'BK_a1000_g0p36', 'e136', ('E174', 'classes/BK_a1000_g0p36'), "E174's cells"),
    _hf('BK_a1000_g1', 'E174', 'BK_a1000_g1', 'e136', ('E174', 'classes/BK_a1000_g1'), "E174's cells"),
    _hf('BK_a1000_g2p4', 'E174', 'BK_a1000_g2p4', 'e136', ('E174', 'classes/BK_a1000_g2p4'), "E174's cells"),
    _hf('F-a3141-g1', 'E174', 'F_a3141_g1', 'e182', ('E174', 'classes/F_a3141_g1'), "E174's cells"),
    # E177's part B, E181's step 3p
    _hf('calyx1000-dep0.01', 'E177', 'calyx1000-dep0.01-p05', 'e182',
        ('E177', 'classes/half/calyx1000-dep0.01-p05/e139'), "E177's part B"),
    _hf('calyx1000-dep0.03', 'E177', 'calyx1000-dep0.03-p05', 'e182',
        ('E177', 'classes/half/calyx1000-dep0.03-p05/e139'), "E177's part B"),
    _hf('fitted-dep0.01-ceil3', 'E181', 'fitted-dep0.01-ceil3-p05', 'e201',
        ('E181', 'classes/half/fitted-dep0.01-ceil3-p05/e139'), "E181's step 3p"),
    # the per-glomerulus line's settings read on the held-out panels (E192's pairs, E193's points, E195's final)
    *(_hf(a, 'E192', a, 'E192', ('E192', p), "E192's pairs") for p, a in E192_PAIRS.items()),
    *(_hf(a, 'E193', a, 'E193', ('E193', a), "E193's points") for a in (
        'F-E193f-Pb-s1-free-x2', 'F-E193f-Pb-s1-ridge-x2', 'F-E193f-Pk-s2-free-x1', 'F-E193f-Pk-s1-ridge-x1',
        'F-E193f-Pbk-s2-free-x0p5', 'F-E193f-Pbk-s1-ridge-x2', 'A1-E193f-Pbk-s2-free-x0p5', 'A1-E193f-Pb-s1-free-x2')),
    _hf('A1-Sb', 'E195', 'A1-Sb', 'E195', ('E195', 'A1-Sb'), "E195's final"),
)
CANDIDATE_BY_NAME: Dict[str, Setting] = {s.name: s for s in CANDIDATES}
FAMILY_AT: Dict[str, str] = {FLIES: 'family@flies', HALF: 'family@0.5s'}
FITTED_AT: Dict[str, str] = {FLIES: 'fitted@flies', HALF: 'fitted@0.5s'}
REFERENCE_NAMES: Tuple[str, ...] = tuple(FAMILY_AT.values()) + tuple(FITTED_AT.values())


# ---------------------------------------------------------------------------
# the open points (the draft's reading of each; planning rulings come from a Fable planner before phase 2)

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='scope',
         point=("'every setting since the stage fit with saved control-mixture runs on all eight wirings': which "
                "experiments. The planner found mixture runs for E136, E139, E176 to E178, E181, E192, E193, E195 and "
                "E198; the archive also holds mixture runs for E141, E144, E145, E158, E161 to E164, E167, E170, E171, "
                "E184, E186 and E188 (on all eight wirings for most), and the class files of E141, E142, E144, E145, "
                "E149, E161, E163, E167 and E171 name the control mixtures as paying or keeping a hold (the lock's "
                "scope_survey, step0_scope_survey.csv: E136-style records only, a lower bound)"),
         options=["(i) the draft: the candidates (CANDIDATES): the stage fit (E136), the ladder and cells read with it "
                  "at 0.5 s (E139, E174), the line at the flies' pulses (E175 to E178, E181, E198) and the "
                  "per-glomerulus settings read on the panels (E192, E193, E195): the planner's list with the "
                  "references' sources",
                  "(ii) every experiment since E136 with saved mixture runs on the eight wirings and a class naming "
                  "the control mixtures: far over 30 (scope_survey), so the limit would need a rule (e.g. the "
                  "experiments' own bases and the settings each named in its letters)",
                  "(iii) the flies' pulses only (E175 to E178, E181, E198) with the references at both pulses: the "
                  "classes megamat's bar at the flies' pulses rests on"],
         draft='(i)',
         means=("(ii) reads the guard for every class of record since the stage fit; (i) for the line the entry "
                "names; (iii) for the classes E198, E201 and E202 rest on")),
    dict(id='settings_limit',
         point="'30 at most', where the draft's scope and filter give more (the lock's settings and filter_counts)",
         options=["(i) the draft: the lock lists every setting the draft filter keeps, and says whether it is within "
                  "30; over 30 a ruling picks the filter options that bring it to 30 or fewer (filter_counts gives "
                  "each option's count and the settings it adds or removes)",
                  "(ii) drop the near-ties of record read against the setting's own base (E192's, E193's) first",
                  "(iii) drop the classes the panels do not decide first (settings_filter (iii))"],
         draft='(i)', means="the settings read in part M; no error is read before the ruling"),
    dict(id='settings_filter',
         point=("'whose class of record names the control mixtures as paying, as a near-tie or as kept by a setting "
                "that holds' (the entry's settings)"),
         options=[
             "(i) the draft: the record lists them among the panels worse (E136's panel_worse in any class, E176's "
             "step 2, E193's and E195's 'pays_on'), or among its near-ties (E192's, E193's, E195's lists), or the "
             "setting holds ('holds', 'stands in') with them read and not worse; records of 'no class' (a bound, a "
             "band or the permuted control) left out; settings with the same runs (the same digests) once",
             "(ii) as (i) with 'no class' records kept: E136's A0, A2, A4 and E174's BK_a1000_g2p4 join (over 30)",
             "(iii) only classes the control mixtures decide (would change if their worse / not worse flipped): "
             "'megamat only' with them among the panels worse, 'holds' and 'stands in', E176's 'does not stand in' "
             "with them among its reasons; E178's cell, E181's two at 'strength at another view's cost' and E139's "
             "F_inhadd3141 leave",
         ],
         draft='(i)',
         means=("(i) and (iii) differ only in the classes the control mixtures do not decide (another stage or view "
                "pays first): (i) reads whether they would still pay there, (iii) reads only classes that turn on "
                "them; the entry's list 'E176, E177, E178, E181, E192, E193, E195 and E198 among them' names E178, "
                "whose cell is 'one stage at another's cost', which (iii) leaves out")),
    dict(id='since_the_stage_fit',
         point="'since the stage fit': whether the stage fit's own arms (E136's A0 to A4) are candidates",
         options=["(i) the draft: yes (A1, the fitted model at 0.5 s, is a reference anyway; A0, A2, A4 are 'no class' "
                  "and leave by settings_filter (i))",
                  "(ii) no: only experiments after E136"],
         draft='(i)', means="the same settings under settings_filter (i); under (ii) of that point, A0, A2, A4 leave"),
    dict(id='near_tie_direction',
         point="a near-tie of record that names the control mixtures 'lower' (E192's 'B at F' and 'J at A1'), not 'worse'",
         options=["(i) the draft: a near-tie in either direction is a role ('near-tie')",
                  "(ii) only a near-tie towards 'worse' is"],
         draft='(i)', means="(ii) removes E192's 'B at F' and 'J at A1' from the settings"),
    dict(id='model_side_of_record',
         point=("the model's side of the reading of record: E137 adds the flies' trial noise to a model; the classes "
                "of record (E136's path) do not"),
         options=["(i) the draft: as uploaded on the record's path (kcq.stage_readings' read_run at E136's seed index, "
                  "no trial noise), so that step I returns E181's and E198's errors; the other readings by E137's "
                  "`read_model_panel` with each reading's trial noise (as E137's 0.45 and 0.32 were read)",
                  "(ii) every reading by E137's reader with its trial noise, as uploaded too (E137's 'as_uploaded' "
                  "in 'z' with noise, 0.73 for the family at 0.5 s where the record reads 0.75): step I's first "
                  "identity is then not of this path",
                  "(iii) every reading without trial noise (E137's no-noise rows: 0.44 and 0.31 for the family)"],
         draft='(i)',
         means=("(i) compares a no-noise record with noised readings in megamat's units; (iii) is like for like in "
                "noise but leaves E137's quoted values; E137's rows say the noise moves the family by 0.01 to 0.06")),
    dict(id='pulse_3s',
         point="how E137's readings apply to the 3 s runs (E137 read E134's 0.5 s runs)",
         options=["(i) the draft: unchanged: the reading's quantile curve set per wiring on the reading's flies' pooled "
                  "trial means, applied to the run's APL-on spike counts (E175's reading at the flies' pulses: the "
                  "counts over the 3 s pulse), the reading's trial noise after the curve (seed NOISE_SEED + the "
                  "wiring's index in the eight)",
                  "(ii) the somata through E82's indicator kernel over the flies' soma window (E175's kernel view, "
                  "beside in E175, in no class)"],
         draft='(i)', means="(ii) would read the saved spike times, which only some settings saved"),
    dict(id='resamples',
         point="how the resamples are drawn",
         options=["(i) the draft: E201's: E143's 1000 draws (numpy default_rng(0), every stage and panel in E143's "
                  "order) for 'mixtures/cmix/on', the panel's four flies by index into E143's lock order (which is "
                  "E137's sorted order, checked), each draw weighting the flies' parts in all the flies' one-fly "
                  "units of the reading; the model read once (E143's side_errors); the same draws under every reading",
                  "(ii) new draws per reading"],
         draft='(i)', means="(ii) would not return E201's shares in step I"),
    dict(id='share_wirings',
         point="'firmly' on the resamples: on T only (E201's share) or on T and the eight wirings",
         options=["(i) the draft: a resample counts where the class (worse, not above) holds on T and on the eight "
                  "wirings, each wiring's error against that resample; E201's share (on T) beside",
                  "(ii) on T only, as E201"],
         draft='(i)', means="(i) is the entry's 'on T and on the eight wirings' on every resample; (ii) is E201's"),
    dict(id='spreads',
         point="the spread per reading and pulse",
         options=["(i) the draft: the SD (ddof 1, E136's _sd) of the family's strength error over its eight wirings, "
                  "against all the panel's flies, under each reading and at each pulse, fixed on every resample "
                  "(E201 kept the spread of record fixed); as uploaded it must return E181's 0.0274 at the flies' "
                  "pulses and 0.0272 at 0.5 s (step I)",
                  "(ii) the spread recomputed on each resample"],
         draft='(i)', means="(ii) moves the bar with the draw"),
    dict(id='near_tie_on_t',
         point="how 'returns', 'turns' and a near-tie read per wiring and on T",
         options=["(i) the draft: on the mean changes (E136's compare): worse = the mean change over T above the "
                  "spread and the mean change over the eight above the spread; not above = both means at or under "
                  "zero; per wiring the changes are tabled beside, in no class",
                  "(ii) per wiring: worse on 6 of 8 wirings (E137's INSIDE_MIN_WIRINGS) and on 3 of 4 of T"],
         draft='(i)', means="(ii) counts wirings; (i) is the classes' compare of record"),
    dict(id='holds_turn',
         point="'returns' and 'turns' for a setting kept by a hold (the control mixtures not worse as uploaded)",
         options=["(i) the draft: it returns where they are not worse in megamat's units either, and turns where they "
                  "are worse there (on T and the eight wirings); no near-tie zone",
                  "(ii) mirror the entry: turns where worse in megamat's units, a near-tie where above the family's "
                  "there but within the spread, returns where not above"],
         draft='(i)', means="(ii) adds near-ties for holds with a small cost in megamat's units"),
    dict(id='reference_class',
         point="the reference a class is read against",
         options=["(i) the draft: the family at the same pulse (the entry's 'worse'), for every setting, whatever the "
                  "reference of its class of record (E176's step 2 and E195's against the fitted model; E192's and "
                  "E193's pairs at the fitted model); the change from the fitted model beside",
                  "(ii) each setting against its class of record's own reference"],
         draft='(i)', means="(ii) reads E176's, E192's, E193's and E195's records like for like"),
    dict(id='guard_view',
         point="the guard (every view) that also makes a panel worse in E136's classify",
         options=["(i) the draft: strength by odor only (the measure in force), the guard's every-view error not read",
                  "(ii) the guard beside, under each reading, in no class"],
         draft='(i)', means="the classes of record count a panel worse when either error is; (i) reads strength only"),
    dict(id='order_statistic',
         point="'the two units order the settings alike'",
         options=["(i) the draft: Spearman's rho over the selected settings but the references of each setting's mean "
                  "change over T from the family at its pulse, as uploaded against megamat's units, both pulses "
                  "together; alike at 0.8 or more",
                  "(ii) per pulse, each at 0.8",
                  "(iii) the changes over the eight wirings"],
         draft='(i)', means="(ii) needs both pulses alike; the 0.5 s settings outnumber the 3 s ones"),
    dict(id='e137_identity',
         point="step I in megamat's units: E137's family values 'from the same saved runs'",
         options=["(i) the draft: E134's saved mixture runs of the family as fitted and held, every wiring, under "
                  "'components_first_block' and 'components_second_block' in 'noise' with the trial noise, return "
                  "E137's rescore_scores.csv strength errors within E137_TOL (0.0005); the quoted 0.45 and 0.32 are "
                  "the fitted family's means",
                  "(ii) the means only, against the quoted 0.45 and 0.32 within 0.005"],
         draft='(i)', means="(i) checks every wiring of both groups"),
    dict(id='leads_arithmetic',
         point="the leads' arithmetic",
         options=["(i) the draft: per setting and reading, each stimulus's two strength entries (rate and mean) put at "
                  "the family's values on the same wiring (E197's entry_stage_errors with the family as the perfect "
                  "view, the other entries unchanged, nothing renormalized), the fall of the change from the family "
                  "on T (the mean over T of the per-wiring falls); the sub-panels: the strength error on the five "
                  "components alone and on the three dilutions alone (each its own reference and one-fly units; the "
                  "model's curve still set on the panel's eight stimuli, as E137's reader sets it, then read on the "
                  "sub-panel); the mixtures over the components and the rise "
                  "(E137's _rise on the reading's model and flies), set beside the flies' range and E168's allowance "
                  "(highest allowance, E168's with_allowance under its fly reading of record)",
                  "(ii) the entries' shares of the squared error instead of falls"],
         draft='(i)', means="(i) gives falls in one-fly units comparable with the spread"),
    dict(id='outcome_d',
         point="'one stimulus's entries carry the depletion at 0.03's cost'",
         options=["(i) the draft: one stimulus whose entries at the family's values take the change from the family "
                  "on T to within the spread (no longer worse), as uploaded",
                  "(ii) one stimulus carrying more than half the change"],
         draft='(i)', means="(ii) is a share (rule 4 calls shares leads either way)"),
    dict(id='other_readings_beside',
         point="the readings beside (first presentations, the components' second block, both blocks)",
         options=["(i) the draft: read and classed against the reading of record the same way, in no letter; listed "
                  "beside (c) where they differ",
                  "(ii) (c) also where a reading beside turns a class"],
         draft='(i)', means="(ii) makes more near-ties ('more readings make more near-ties', the entry)"),
    dict(id='outcome_a_scope',
         point="(a)'s 'every class the control mixtures decide returns in megamat's units'",
         options=["(i) the draft: every selected setting with a role (not the references): its class in megamat's "
                  "units is 'returns', or 'not worse as uploaded' with not worse in megamat's units either (a near-tie "
                  "of record that is not worse than the family's under either reading)",
                  "(ii) only the settings that pay against the family as uploaded (worse on T and the eight), and the "
                  "holds"],
         draft='(i)', means=("under (i) a near-tie of record read against its own base (E192's, E193's) counts only "
                             "where this read against the family finds it worse; (ii) leaves those out of (a)")),
    dict(id='family_at_half',
         point=("the family at 0.5 s: E137's quoted 0.45 and 0.32 are its family as fitted (E134's 'mixtures_fitted' "
                "runs); the family of record at 0.5 s (E136's 'family', E181's spreads, E201's references) is E134's "
                "held runs, which E137 read at 0.433 and 0.267"),
         options=["(i) the draft: step I checks both of E137's groups on every wiring (e137_identity (i)); the family "
                  "of record at 0.5 s (held) is the reference and its spread the spread at 0.5 s",
                  "(ii) the family as fitted is the reference at 0.5 s in megamat's units"],
         draft='(i)', means="(ii) would read 0.5 s's classes against another family than the record's"),
    dict(id='parts_a_v_lock',
         point=("parts A and V (experiments/E203_other_panels.py, disco's) read errors under readings other than the "
                "one of record; its `require_lock()` accepts this draft lock"),
         options=["(i) the draft: parts A and V wait for the final lock, like step I (`require_lock(final=True)`, a "
                  "one-line change there, disco's to make)",
                  "(ii) they may run under the committed draft, the entry naming them beside"],
         draft='(i)', means="(ii) reads errors under other readings before the open points are ruled"),
)


# the rulings on the open points (notes/E203_rulings.md section 1, as returned; "(changes the entry)" marks a ruling
# that changes the entry's text, whose changed lines are WITH_RULINGS_BLOCK)
RULINGS: Dict[str, Tuple[str, str]] = {
    'scope': ('(i), with the outcomes worded to it (changes the entry)',
              "The entry's limit and its own list fix the scope, and its question is the line megamat's bar at the "
              "flies' pulses rests on. The experiments left out are at 0.5 s and off that line. Lock: a `not_read` list "
              "(E141, E142, E144, E145, E149, E161, E163, E167, E171, from the scope survey); (a) and (h) say \"among the "
              "settings read\"."),
    'settings_limit': ('(i)', "30 counts the references. Rulings 3 and 5 give 29, so no further rule is needed."),
    'settings_filter': ('(i)', "The entry's Definitions name paying, near-ties and holds, and list E178 and E193, which "
                               "(iii) drops. A \"no class\" record has no class to return. Settings with the same runs "
                               "are read once, and the row names both records (E139's F_inhadd3141 and E174's "
                               "F_a3141_g1)."),
    'since_the_stage_fit': ('(i)', "The stage fit is the first of \"since\", and its A1 is the fitted model."),
    'near_tie_direction': ('(ii) (differs; changes the entry)',
                           "The entry asks what costs rest on. A near-tie of record that names the control mixtures "
                           "\"lower\" names no cost and keeps no hold, so nothing there can return or turn. E192's \"B at "
                           "F\" and \"J at A1\" leave; \"B at A1\" stays."),
    'model_side_of_record': ('(i), with one reading beside (changes the entry)',
                             "The reading of record must be the record's own for \"returns\" to mean anything. Megamat's "
                             "footing has the flies' trial noise on the model (the main goal's like for like; E137's "
                             "0.45 and 0.32 have it). The two readings then differ in units, criterion and noise at "
                             "once. So add `as_uploaded_noise`: E137's own as-uploaded reading (session z, with the "
                             "trial noise), beside, in no class and no letter. Every turn or near-tie is stated with "
                             "it. Where it is already not worse, the noise carries the difference and not the units."),
    'pulse_3s': ("(i), with an identity (changes the entry's step I)",
                 "The entry names spike counts. The reader is unchecked on 3 s runs, so step I adds: E137's reader under "
                 "\"as_uploaded\" in z without trial noise returns the record path's errors, for every setting the first "
                 "identity reads, on every wiring within 0.0005. At 0.5 s E137 found this to 4.4e-16."),
    'resamples': ('(i)', "E201's shares need them, and the same draws pair the readings."),
    'share_wirings': ('(i)', "It is the entry's \"worse\" on every resample; E201's share on T goes beside."),
    'spreads': ('(i), made precise',
                "Step I checks the two as-uploaded spreads against E181's of record (0.0274 at the flies' pulses, 0.0272 "
                "at 0.5 s) within 0.0005. The family's spread also serves the five settings read against the fitted "
                "model, as their records do."),
    'near_tie_on_t': ('(i)', "It is the record's own compare."),
    'holds_turn': ('(i)', "It is the record's rule applied in megamat's units: a hold of record is any cost within the "
                          "spread. Three of the five holds already lie 0.028 to 0.031 above the family on the eight "
                          "wirings as uploaded (0.012 to 0.018 on T; spread 0.027), so (ii) would make them near-ties by "
                          "construction."),
    'reference_class': ("(ii) (differs; changes the entry's \"worse\")",
                        "A class of record returns only if its own comparison is read again. Five settings were classed "
                        "against the fitted model: threshold accommodation's two (E176), E192's \"B at A1\", E193's "
                        "point at the fitted model and E195's A1-Sb. Their reference is the fitted model at the same "
                        "pulse, which the lock already holds: E192's and E195's \"A1-base\" on a panel is E136's saved "
                        "A1 read. The other 21 keep the family. The change from the family stays beside for every "
                        "setting, and the order statistic uses it."),
    'guard_view': ('(ii), limited (differs)',
                   "E136's classify counts a panel worse when either error is, so \"(b) keeps every panel\" cannot be "
                   "said on strength alone. Read the every-view error under the reading of record and in megamat's "
                   "units, with its own spread, beside, in no class and no letter. Of record its spread at this panel is "
                   "0.204, and E137 found its sharing part made by the units (3.15 in session z against 1.74). A (b), "
                   "(e) or (h) statement names it."),
    'order_statistic': ('(ii) (differs; changes the entry)',
                        "Per pulse, each at 0.8: the pulse is Tom's and Yang's, and a pooled rho ranks changes from two "
                        "families together. It is read over every setting but the family (13 and 14 settings), on the "
                        "mean change over T from the family. (a) needs both pulses. The pooled rho and the eight "
                        "wirings' go beside."),
    'e137_identity': ('(i)', 'Every wiring of both groups.'),
    'leads_arithmetic': ('(i)', "with each stimulus's entries put at the values of the setting's reference of record "
                                "(ruling 13)."),
    'outcome_d': ('(i)', "It is in one-fly units against the spread; a share would be a second lead of the same thing."),
    'other_readings_beside': ('(i)', "The entry puts them beside. E136, E139 and E174 already scored their 0.5 s arms "
                                     "against the components' second block, beside."),
    'outcome_a_scope': ('(i), with two changes (changes the entry)',
                        "The fitted model at 0.5 s is classed: \"holds\" is the stage fit's own class, and the control "
                        "mixtures keep it. Unclassed: the family at each pulse, and the fitted model at the flies' pulses "
                        "(no role). A setting not worse as uploaded and worse in megamat's units is \"pays in megamat's "
                        "units only\", not \"turns\". It blocks (a) and counts in (h), with its direction named."),
    'family_at_half': ('(i)', "The held family is the record's reference at 0.5 s. The entry's 0.45 and 0.32 are the "
                              "family as fitted, and step I checks both groups."),
    'parts_a_v_lock': ('(i)', 'disco has already made the change (7618c83).'),
}
# the rulings on points the draft did not list (section 1's last list)
ADDED_RULINGS: Dict[str, str] = {
    'firmness': ("Letters are given on the classes against all four flies, each stated with its share. (b) is written "
                 "\"firm\" on 0.8 or more of the resamples, \"at the threshold\" within 0.025 of 0.8 (E182's rule), else "
                 "\"not firm\". A (b) that is not firm goes to Tom and Yang as a near-tie (rule 5)."),
    'h_scope': ("(h) covers every classed setting but the three of (b) and (e). The draft's code left out all four at "
                "3141, so the cell at 3141 (E178) was in no letter."),
    'g_rule': ("(g) needs neither set to return, for a setting worse of record with both sets read. One set returning is "
               "a near-tie, listed. The draft's code gave (g) on either set."),
    'with_b': ("\"With (b)\". \"Keeps every panel\" is said only where the depletion at 0.03 is not worse on the 13 "
               "matched odors with APL on and off, on sets i and j, and on the every-view error in megamat's units. "
               "Otherwise the statement names the panel."),
    'step_i_tiers': 'Step I in three tiers, section 6.',
}
# disco's eight choices for parts A and V (section 2; applied by disco, recorded here)
DISCO_CHOICES: Dict[str, str] = {
    'D1': ("stands, with a wording (changes the entry's Realism line): \"Part A scores the APL16 somata on the 13; the "
           "curve of record is set on all 16, so paa, euc and -aPine still enter through the curve.\""),
    'D2': ("stands. The same rule on both sides (T and the eight). part_a.json and part_v.json also keep the record's "
           "own T-only flag, and the note names any panel where the two differ."),
    'D3': "stands. The entry names E199's reader.",
    'D4': ("differs. Accommodation under E198's name stands. An arm that differs from the final lock's stops the part: a "
           "part reads only what the lock names."),
    'D5': 'stands, moot. Rulings 3 and 5 keep all four settings at 3141 in the lock.',
    'D6': 'stands. A dropped set gives (g) no say for that setting.',
    'D7': 'stands.',
    'D8': "stands, with D1's sentence in the json and the note.",
    'part_v_identity': ("Added to part V: part A's identity. Its runs, read as of record on validation2, return E181's "
                        "and E198's errors within 0.0005 on every wiring, or it stops."),
    'f_g_shares': '(f) and (g) carry no share (no resamples of those flies). They are leads on all the flies.',
}
# the block under the entry's Status (section 5), which holds where it differs from the entry
WITH_RULINGS_BLOCK = (
    '*Definitions and outcomes under the rulings* (a Fable subagent, claude-fable-5-2, spawned from viki '
    '2026-12-21 21:47; notes/E203_rulings.md). Where the entry and this block differ, this block holds.\n'
    '- **The settings:** 29, of the stage fit (E136), the ladder and cells read with it (E139, E174), the'
    " line at the flies' pulses (E175 to E178, E181, E198) and the per-glomerulus settings read on the "
    'panels (E192, E193, E195). A near-tie of record counts where it names the control mixtures "worse". '
    "26 are classed; the family at each pulse and the fitted model at the flies' pulses are references "
    'only.\n'
    '- **Not read:** the settings of E141, E142, E144, E145, E149, E161, E163, E167 and E171 whose '
    'classes name the control mixtures.\n'
    "- **The readings:** the entry's, the reading of record on the record's path (no trial noise on the "
    "model). Also beside: as uploaded with the flies' trial noise (E137's own as-uploaded reading), and "
    "the every-view error under the reading of record and in megamat's units.\n"
    '- **"Worse":** above its reference of record\'s by more than the spread, on T and on the eight '
    "wirings. The reference is the fitted model at the same pulse for five settings (E176's two, E192's "
    '"B at A1", E193\'s point at the fitted model, E195\'s A1-Sb) and the family for the others. The spread'
    " is the family's.\n"
    "- **A hold** returns where the control mixtures are not worse in megamat's units, and turns where "
    'they are. **"Pays in megamat\'s units only":** not worse as uploaded, worse in megamat\'s units.\n'
    '- **"Order alike":** Spearman\'s ρ of the settings\' mean changes over T from the family, 0.8 or more '
    'at each pulse.\n'
    '- **Step I** also checks the two spreads of record. Three added identities stop it for a ruling and '
    'give no letter. A setting whose change of record does not return within 0.0005 is not classed, and '
    '(a) is then not given.\n'
    '- (z) **An identity of the entry fails** (1 in 12). It stops.\n'
    '- (a) **The guard returns among the settings read** (1 in 4): each of the 26 classes is "returns" or'
    ' "not worse under either reading", and the two units order the settings alike at each pulse.\n'
    "- (b) **The largest fall's class turns** (1 in 6): at the depletion at 0.03 at the cell the control "
    'mixtures are worse as uploaded and not above the family\'s in megamat\'s units. Written "firm" on 0.8 '
    'or more of the resamples, "at the threshold" within 0.025 of it, else "not firm".\n'
    '- (c) **Neither** (1 in 2).\n'
    "- (d) **One stimulus's entries carry the depletion at 0.03's cost** (1 in 3): put at the family's "
    'values, they take its change on T within the spread, as uploaded.\n'
    '- (e) as the entry has it (1 in 3).\n'
    '- (f) as the entry has it (1 in 5), on the 13 odors scored; the curve of record is set on all 16.\n'
    '- (g) **Their cost at validation2 returns on neither set i nor set j** (1 in 4).\n'
    "- (h) **Another class among the settings read turns, or pays in megamat's units only** (1 in 2): any"
    ' classed setting but the three of (b) and (e), the cell at 3141 included.\n'
    '- **With (b):** to Tom and Yang as the entry says, with the as-uploaded reading with trial noise '
    'beside it. "Keeps every panel" only where the depletion at 0.03 is not worse on the 13 matched '
    "odors, on sets i and j, and on the every-view error in megamat's units. A (b) that is not firm goes "
    'as a near-tie.\n'
)
# the rulings' last section, which extends what was in view (`in_view`)
IN_VIEW_RULINGS = (
    "the rulings' planner (notes/E203_rulings.md, 'What I read, and what I did not'): read the brief; CLAUDE.md and "
    "docs/main_goal.md; the entry and its Status; notes/E203_entry_planner.md and notes/E200_rulings.md; chat.md from "
    "21:00 to 21:51; the draft lock (b20ac90) in full; step 0's settings, candidates and scope survey; "
    "E203_guard_readings.py and E203_other_panels.py; E137's reader and the opening of its note; E136's `compare`, "
    "`classify` and `score_e137_beside`; the opening of E201's note. Values of record in view, all as uploaded: the "
    "control mixtures' errors in E181's and E198's score_panels.csv (means on T and on the eight wirings); their "
    "comparisons in E176's, E181's, E193's and E195's class files; E192's letters. The rulings do not rest on them, "
    "except ruling 12's reason. Under another reading, the family only: E137's stage table (0.73, 0.62, 0.45, 0.32, "
    "0.34 with their ranges). Labels only, no value: the three score_panels_e137.csv files; for the control mixtures "
    "they hold the components' second block alone, so no setting but the family has been read in megamat's units at "
    "either pulse. Not checked: nothing was run beyond printing those files; whether E203's loaders return the runs "
    "those three files scored, and BK_a1000_g1's as-uploaded change on the eight wirings, are the code subagent's to "
    "confirm. E196's, E197's, E201's and E202's ruling notes were not read beyond E202's opening.")


def open_point(pid: str) -> dict:
    for p in OPEN_POINTS:
        if p['id'] == pid:
            return p
    raise KeyError(pid)


def ruled_open_points() -> List[dict]:
    """Every open point with its ruling ('ruling': the option ruled, 'ruling_text': the planner's reason)."""
    out = []
    for p in OPEN_POINTS:
        v, t = RULINGS[p['id']]
        out.append(dict(p, ruling=v, ruling_text=t))
    return out


# ---------------------------------------------------------------------------
# folders and files

def _E182():
    from experiments import E182_pulse_classes_fly_sampling as X
    return X


def _E201():
    from experiments import E201_pulse_falls_fly_sampling as Y
    return Y


def _E137():
    from experiments import E137_heldout_readings as R137
    return R137


def _E143():
    from experiments import E143_megamat_fly_sampling as M
    return M


def _F():
    from experiments import E136_stage_population_fit as F
    return F


def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def results_dir() -> Path:
    """<shared>/results/E203_guard_readings/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E203_guard_readings/[<part>/] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    """results/E203_guard_readings/lock.json."""
    return results_dir() / LOCK_NAME


def _host() -> str:
    import socket
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _res(experiment: str, *parts: str) -> Path:
    return H.shared_dir() / 'results' / experiment / Path(*parts)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def write_csv(df: pd.DataFrame, name: str) -> Path:
    """A table to results/E203_guard_readings/<name>, written atomically."""
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _sha256_file(path: Path) -> str:
    return _E137().sha256_file(Path(path))


def _rel(p: Path) -> str:
    p = Path(p)
    for root, lab in ((H.HERE, '<queue>/'), (H.shared_dir(), '<shared>/')):
        try:
            return lab + str(p.relative_to(root))
        except ValueError:
            continue
    return str(p)


def _abs(s: str) -> Path:
    s = str(s)
    if s.startswith('<shared>/'):
        return H.shared_dir() / s[len('<shared>/'):]
    if s.startswith('<queue>/'):
        return H.HERE / s[len('<queue>/'):]
    return Path(s)


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=_rel(p), sha256=_sha256_file(p) if Path(p).exists() else None) for k, p in files.items()}


def lock_sha(rec: Mapping) -> str:
    """The sha256 of a lock's contents: its JSON without 'sha256', 'time' and 'host' (E161's rule, E175's
    `_lock_sha`)."""
    import hashlib
    x = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(x, sort_keys=True).encode()).hexdigest()


def _commits() -> dict:
    return H.code_commits()


# ---------------------------------------------------------------------------
# the classes of record (pure on the loaded files)

def _at(doc, key: str):
    """The record at a '/'-separated key of a loaded class file (None where absent)."""
    x = doc
    for k in str(key).split('/'):
        if isinstance(x, dict) and k in x:
            x = x[k]
        else:
            return None
    return x


def _cmix_of(panels: Optional[Mapping]) -> dict:
    c = (panels or {}).get(CMIX_KEY) if isinstance(panels, Mapping) else None
    if not isinstance(c, Mapping):
        return dict(complete=False)
    return dict(complete=bool(c.get('complete')), change=c.get('change'), spread=c.get('spread'),
                worse=c.get('worse_than_spread'), n=c.get('n'), ref=c.get('ref'), arm=c.get('arm'))


def class_record(s: Setting, docs: Mapping[str, Mapping]) -> Optional[dict]:
    """A candidate's class of record from its source's loaded class file (`docs`: per source, the JSON), in one form
    (pure): 'source', 'key', 'cls', 'reference', 'panel_worse' (the panels the record counts worse or paying),
    'near_ties' (the record's near-ties that name the control mixtures), 'cmix' (their comparison where the record
    holds it); None where the setting has no record (the family)."""
    src, key = s.record
    if not src:
        return None
    doc = docs.get(src) or {}
    out = dict(source=src, key=key, cls=None, reference=None, panel_worse=[], near_ties=[], cmix=dict(complete=False),
               found=False)
    if src in ('E136', 'E139', 'E174', 'E175', 'E177', 'E178', 'E181', 'E198'):
        rec = _at(doc, key)
        if not isinstance(rec, Mapping):
            return out
        out.update(found=True, cls=rec.get('cls') or rec.get('status'), panel_worse=list(rec.get('panel_worse') or []),
                   cmix=_cmix_of(rec.get('panels')),
                   reference={'E174': (doc.get('reference') or 'family')}.get(src, 'family'))
        if rec.get('reasons'):
            out['reasons'] = list(rec['reasons'])
    elif src == 'E176':
        rec = _at(doc, key)
        if not isinstance(rec, Mapping):
            return out
        out.update(found=True, cls='stands in' if rec.get('stands') else 'does not stand in',
                   panel_worse=list(rec.get('panel_worse') or []), cmix=_cmix_of(rec.get('panels')),
                   reference='fitted')
    elif src == 'E192':
        nts = [str(n) for n in ((doc.get('letters') or {}).get('near_ties') or []) if str(n).startswith(f'{key}:')]
        out.update(found=bool(nts) or key in ((doc.get('letters') or {}).get('pairs') or []),
                   cls=f'pair of record ({key})', reference='the pair at its base',
                   near_ties=[n for n in nts if CMIX in n])
    elif src == 'E193':
        recs = {str(p.get('name')): p for p in (doc.get('points') or []) + (doc.get('fitted_model') or [])}
        p = recs.get(key)
        if p is None:
            return out
        pc = p.get('panel_classes_all8') or p
        pays = [str(x) for x in (p.get('pays_on') or []) + (pc.get('pays_on') or [])]
        nts = [str(x) for x in (p.get('near_ties') or []) + (pc.get('near_ties') or [])]
        out.update(found=True, cls=p.get('e139_class') or p.get('e139_class_vs_fitted'),
                   reference='the family' if 'e139_class' in p else 'the fitted model',
                   panel_worse=[CMIX_KEY if x == CMIX else x for x in dict.fromkeys(pays)],
                   near_ties=[n for n in dict.fromkeys(nts) if CMIX in n],
                   cmix=dict(complete=CMIX_KEY in (p.get('panel_changes_all8') or p.get('panel_changes') or {}),
                             change=((p.get('panel_changes_all8') or p.get('panel_changes') or {}).get(CMIX_KEY)
                                     or {}).get('change')))
    elif src == 'E195':
        p = (doc.get('finals') or {}).get(key)
        if not isinstance(p, Mapping):
            return out
        out.update(found=True, cls=p.get('cls'), reference=(p.get('guard') or {}).get('against'),
                   panel_worse=list(p.get('panels_pay_on') or []),
                   near_ties=[str(n) for n in (p.get('near_ties') or []) if CMIX in str(n)],
                   cmix=dict(complete=CMIX_KEY in (p.get('panel_changes') or {}),
                             change=((p.get('panel_changes') or {}).get(CMIX_KEY) or {}).get('change')))
    else:
        raise ValueError(f'{s.name}: no class source {src!r}')
    return out


def cmix_role(record: Optional[Mapping]) -> Optional[str]:
    """How one class record names the control mixtures (pure): PAYS (among the panels worse or paying), NEAR_TIE_ROLE
    (among its near-ties), KEPT (the setting holds with them read and not worse), or None."""
    if not record or not record.get('found'):
        return None
    if CMIX_KEY in (record.get('panel_worse') or []):
        return PAYS
    if record.get('near_ties'):
        return NEAR_TIE_ROLE
    cm = record.get('cmix') or {}
    if str(record.get('cls')) in HOLD_CLASSES and cm.get('complete') and not cm.get('worse'):
        return KEPT
    return None


def is_no_class(record: Optional[Mapping]) -> bool:
    return bool(record) and str(record.get('cls')) in NO_CLASS


def load_class_docs() -> Dict[str, dict]:
    """Every class file of record (CLASS_FILES), loaded."""
    return {src: _read_json(_res(exp, f)) for src, (exp, f) in CLASS_FILES.items()}


def class_file_paths() -> Dict[str, Path]:
    return {f'{exp}_{Path(f).name}': _res(exp, f) for src, (exp, f) in CLASS_FILES.items()}


# ---------------------------------------------------------------------------
# loading a setting's saved runs

@contextlib.contextmanager
def e136() -> Iterator[object]:
    """E136's module on E139's measure with every name this experiment reads at 0.5 s registered (E182's, then E139's
    rungs and fit, E174's cells), for the block."""
    from experiments import E139_normalization_ladder as E139m
    from experiments import E174_pn_gain_ladder as L
    with _E182().e136() as F:
        for s in CANDIDATES:
            if s.loader != 'e136' or s.arm in ('A0', 'A1', 'A2', 'A3', 'A4'):
                continue
            if s.source == 'E139':
                if E139m.fit_rung(s.arm) is not None:
                    F.register_variant(s.arm, E139m.load_fit_run)
                else:
                    E139m.register_variants(F, [s.arm])
            elif s.source == 'E174':
                L.register_variants(F, [s.arm])
        yield F


_MODULES = {'E192': 'experiments.E192_fitted_gains_panels', 'E193': 'experiments.E193_pooled_glomerulus_gains',
            'E195': 'experiments.E195_apl_drive_stages'}


def load_setting_run(s: Setting, wiring: str, F=None):
    """A setting's saved control-mixture run (the mixtures input) on one wiring, None if absent: E201's or E182's
    loader of its name (E175's runner's reads without the other windows' files; E136's `load_read` of the registered
    name), E136's `load_read` of a registered arm, or E192's / E193's / E195's `load_run` of its tag."""
    if s.loader == 'e201':
        Y = _E201()
        return Y.load_setting_run(Y.SETTING_BY_NAME[s.name], INPUT, wiring, F)
    if s.loader == 'e182':
        X = _E182()
        return X.load_setting_run(X.SETTING_BY_NAME[s.name], INPUT, wiring, F)
    if s.loader == 'e136':
        if F is None:
            with e136() as F2:
                return load_setting_run(s, wiring, F2)
        return F.load_read(F.ReadPoint(s.arm, INPUT, wiring, None))
    if s.loader in _MODULES:
        import importlib
        mod = importlib.import_module(_MODULES[s.loader])
        return mod.load_run(f'{s.arm}_{INPUT}_{wiring}')
    raise ValueError(f'{s.name}: loader {s.loader!r}')


def run_entry(run) -> dict:
    """A run's entry in the inventory (E182's `run_entry`: its tag, source, folders, every file's sha256 and a digest),
    with its pulse as the run records it (its 'pulse' or timing; 0.5 s where it records none) and whether it holds the
    control mixtures' KC somata with APL on."""
    from kcq import stage_readings as R
    e = dict(_E182().run_entry(run))
    info = dict(run.info or {})
    pulse = info.get('pulse')
    if pulse is None:
        pulse = (info.get('timing') or {}).get('time_stim_end')
    e['pulse_s'] = float(pulse) if pulse is not None else 0.5
    e['pulse_recorded'] = pulse is not None
    try:
        sc = run.conditions['on']['spike_counts']
        e['n_kcs'] = int(sc.shape[0])
        e['n_stimuli'] = int(sc.shape[1])
        e['cmix_stimuli'] = int(len(dict(R.run_panels(run, 'kc_soma')).get(CMIX) or ()))
    except (KeyError, AttributeError):
        e['n_kcs'] = e['n_stimuli'] = e['cmix_stimuli'] = 0
    return e


def complete(entries: Mapping[str, Mapping], pulse: str) -> Tuple[bool, List[str]]:
    """Whether a setting's inventory entries (per wiring) are complete (pure): a run on each of the eight wirings, each
    at the setting's pulse. Returns (complete, the problems)."""
    bad = []
    for w in ALL_WIRINGS:
        e = entries.get(w) or {}
        if not e or e.get('missing'):
            bad.append(f'{w}: not saved')
            continue
        if abs(float(e.get('pulse_s', np.nan)) - PULSE_SECONDS[pulse]) > 1e-9:
            bad.append(f"{w}: pulse {e.get('pulse_s')} s")
        if int(e.get('cmix_stimuli', len(CMIX_COMPONENTS) + len(CMIX_DILUTIONS))) != len(CMIX_COMPONENTS) + len(
                CMIX_DILUTIONS):
            bad.append(f"{w}: {e.get('cmix_stimuli')} of the control mixtures' 8 stimuli")
    return not bad, bad


def inventory(names: Optional[Sequence[str]] = None, log=print) -> Dict[str, Dict[str, dict]]:
    """Step 0: per candidate (of `names`) and wiring, its saved control-mixture run's entry (`run_entry`) or
    {'missing': True}. Every run is loaded once for its files; no error is read."""
    out: Dict[str, Dict[str, dict]] = {}
    with e136() as F:
        for s in CANDIDATES:
            if names is not None and s.name not in names:
                continue
            t0 = time.time()
            for w in ALL_WIRINGS:
                err = ''
                try:
                    r = load_setting_run(s, w, F)
                except Exception as ex:          # a loader's failure is listed, not fatal: the run counts as missing
                    r = None
                    err = f'{type(ex).__name__}: {ex}'
                    log(f'inventory: {s.name} {w}: {err}')
                out.setdefault(s.name, {})[w] = (dict(missing=True, error=err) if r is None else run_entry(r))
                del r
            log(f'inventory: {s.name} ({time.time() - t0:.0f} s)')
    return out


def duplicates(inv: Mapping[str, Mapping[str, Mapping]]) -> Dict[str, str]:
    """Candidates whose eight runs are another's (the same digest on every wiring; pure): {name: the first such name
    in CANDIDATES order}."""
    seen: Dict[Tuple[str, ...], str] = {}
    out = {}
    for s in CANDIDATES:
        e = inv.get(s.name) or {}
        dg = tuple(str((e.get(w) or {}).get('digest')) for w in ALL_WIRINGS)
        if any(d in ('None', '') for d in dg):
            continue
        if dg in seen:
            out[s.name] = seen[dg]
        else:
            seen[dg] = s.name
    return out


def candidate_rows(docs: Mapping[str, Mapping], inv: Mapping[str, Mapping[str, Mapping]]) -> pd.DataFrame:
    """One row per candidate (pure): its class of record, the control mixtures' role there, its runs, whether it is a
    reference, a 'no class' record, a duplicate of another candidate's runs."""
    dup = duplicates(inv)
    rows = []
    for s in CANDIDATES:
        rec = class_record(s, docs)
        ok, bad = complete(inv.get(s.name) or {}, s.pulse)
        cm = (rec or {}).get('cmix') or {}
        rows.append(dict(
            name=s.name, pulse=s.pulse, source=s.source, arm=s.arm, loader=s.loader, group=s.group,
            record=f'{s.record[0]}:{s.record[1]}' if s.record[0] else '', record_found=bool((rec or {}).get('found')),
            cls=(rec or {}).get('cls'), reference_of_record=(rec or {}).get('reference'),
            reference_of_record_ruled=reference_of_record(s, rec),
            role=cmix_role(rec), no_class=is_no_class(rec), is_reference=s.name in REFERENCE_NAMES,
            cmix_in_panel_worse=CMIX_KEY in ((rec or {}).get('panel_worse') or []),
            cmix_near_ties='; '.join((rec or {}).get('near_ties') or []),
            cmix_read_of_record=bool(cm.get('complete')), cmix_worse_of_record=cm.get('worse'),
            panel_worse='; '.join((rec or {}).get('panel_worse') or []),
            runs_complete=ok, run_problems='; '.join(bad), duplicate_of=dup.get(s.name, '')))
    return pd.DataFrame(rows)


# classes the control mixtures do not decide (another stage or view pays first; OPEN_POINTS settings_filter (iii))
NOT_DECIDED_BY_PANELS: Tuple[str, ...] = ("one stage at another's cost", "strength at another view's cost",
                                          'does not improve')


def select_settings(rows: pd.DataFrame, no_class: bool = False, near_tie_lower: bool = False,
                    decided_only: bool = False) -> List[str]:
    """The entry's filter as ruled (pure; settings_filter (i), near_tie_direction (ii)): the references at each pulse,
    then every candidate with a role whose runs are complete on the eight wirings, not a duplicate of another's runs,
    and (unless `no_class`) not a 'no class' record; a near-tie that names the control mixtures only 'lower' is no role
    (with `near_tie_lower` it is, the draft's reading); with `decided_only` (settings_filter (iii)) a class the panels do
    not decide is left out. In the candidates' order, the flies' pulses first. The limit (MAX_SETTINGS) is
    `within_limit`'s."""
    def _s(x) -> str:
        return x if isinstance(x, str) else ''

    keep = [n for n in REFERENCE_NAMES if n in set(rows['name'])]
    for r in rows.itertuples():
        if r.name in keep or not _s(r.role) or not bool(r.runs_complete) or _s(r.duplicate_of):
            continue
        if bool(r.no_class) and not no_class:
            continue
        if r.role == NEAR_TIE_ROLE and not near_tie_lower and 'worse' not in _s(r.cmix_near_ties):
            continue
        if decided_only and str(r.cls) in NOT_DECIDED_BY_PANELS:
            continue
        keep.append(r.name)
    order = {s.name: i for i, s in enumerate(CANDIDATES)}
    return sorted(dict.fromkeys(keep), key=lambda n: (PULSES.index(CANDIDATE_BY_NAME[n].pulse), order[n]))


def within_limit(names: Sequence[str], max_settings: int = MAX_SETTINGS) -> bool:
    """Whether a settings list keeps the entry's limit (30 at most)."""
    return len(names) <= max_settings


FILTER_OPTIONS: Dict[str, dict] = {
    "as ruled: settings_filter (i), near_tie_direction (ii) (near-ties 'worse' only)": {},
    "the draft: settings_filter (i), near_tie_direction (i)": dict(near_tie_lower=True),
    "settings_filter (ii): 'no class' kept": dict(no_class=True),
    'settings_filter (iii): only classes the panels decide': dict(decided_only=True),
}


def reference_of_record(s: Setting, record: Optional[Mapping]) -> str:
    """'fitted' where a setting's class of record compares it with the fitted model at the same pulse (E176's step 2;
    E192's pairs at A1; E193's points at the fitted model; E195's finals against 'A1-base'), else 'family' (pure; the
    rulings, 13)."""
    if not record:
        return 'family'
    ref = str(record.get('reference') or '')
    if record.get('source') == 'E192':
        return 'fitted' if str(record.get('key', '')).endswith('at A1') else 'family'
    return 'fitted' if ref in ('fitted', 'the fitted model', 'A1-base', 'A1') else 'family'


def reference_name(s: Setting, reference: str) -> str:
    """The lock's name of a setting's reference at its pulse."""
    return (FITTED_AT if reference == 'fitted' else FAMILY_AT)[s.pulse]


def settings_detail(rows: pd.DataFrame, settings: Sequence[str]) -> List[dict]:
    """Per selected setting its candidates row with its reference of record ('reference', 'reference_name'),
    'classed' (a role and not a reference only; the rulings, 20) and the records of the same runs read once
    ('same_runs_as'; the rulings, 3) (pure)."""
    by = {r['name']: r for r in json.loads(rows.to_json(orient='records'))}
    out = []
    for n in settings:
        r = dict(by[n])
        s = CANDIDATE_BY_NAME[n]
        ref = r.get('reference_of_record_ruled') or 'family'
        r.update(reference=ref, reference_name=reference_name(s, ref),
                 classed=bool(isinstance(r.get('role'), str) and r.get('role')) and n not in UNCLASSED,
                 same_runs_as=[dict(name=k, record=by[k].get('record'), cls=by[k].get('cls'))
                               for k, v in by.items() if v.get('duplicate_of') == n])
        out.append(r)
    return out


def check_ruled(settings: Sequence[str], detail: Sequence[Mapping]) -> List[str]:
    """The differences of a settings list and its detail from the rulings' section 3 (pure): the 29 in their order,
    the five against the fitted model, 26 classed and the three references unclassed. [] where none."""
    bad = []
    if list(settings) != list(RULED_SETTINGS):
        bad.append(f'settings: {len(settings)} not the ruled 29 (missing {sorted(set(RULED_SETTINGS) - set(settings))}, '
                   f'extra {sorted(set(settings) - set(RULED_SETTINGS))}, or not in order)')
    fitted = sorted(d['name'] for d in detail if d.get('reference') == 'fitted')
    if fitted != sorted(RULED_FITTED_REFERENCE):
        bad.append(f'read against the fitted model: {fitted}, not {sorted(RULED_FITTED_REFERENCE)}')
    unclassed = sorted(d['name'] for d in detail if not d.get('classed'))
    if unclassed != sorted(UNCLASSED):
        bad.append(f'unclassed: {unclassed}, not {sorted(UNCLASSED)}')
    return bad


def filter_counts(rows: pd.DataFrame) -> Dict[str, dict]:
    """The settings under each option of the open points that change the list (pure): their number and the names
    each adds to or removes from the draft's."""
    base = select_settings(rows)
    out = {}
    for lab, kw in FILTER_OPTIONS.items():
        x = select_settings(rows, **kw)
        out[lab] = dict(n=len(x), within_limit=within_limit(x), adds=[n for n in x if n not in base],
                        removes=[n for n in base if n not in x])
    return out


def _with_record(name: str, lock: Optional[Mapping]) -> Setting:
    """A candidate with its role, class and class file from the lock's settings detail (as it is where the lock holds
    none)."""
    import dataclasses
    s = CANDIDATE_BY_NAME[name]
    det = {r.get('name'): r for r in ((lock or {}).get('settings_detail') or [])}.get(name)
    if not det:
        return s
    exp_file = CLASS_FILES.get(s.record[0])
    return dataclasses.replace(s, role=str(det.get('role') or ''), cls=str(det.get('cls') or ''),
                               source_file=f'results/{exp_file[0]}/{exp_file[1]}' if exp_file else '')


def settings_from_lock(lock: Mapping) -> List[Setting]:
    """The lock's settings, in its order, with their roles and classes of record."""
    return [_with_record(n, lock) for n in lock['settings']]


def setting_names(lock: Optional[Mapping] = None, pulse: Optional[str] = None) -> List[str]:
    """The settings' names (of one pulse), in the lock's order."""
    lock = require_lock(check=False) if lock is None else lock
    return [n for n in lock['settings'] if pulse is None or CANDIDATE_BY_NAME[n].pulse == pulse]


def setting_by_name(name: str, lock: Optional[Mapping] = None) -> Setting:
    if lock is not None and name not in lock['settings']:
        raise KeyError(f'{name} is not one of the lock\'s settings')
    return _with_record(name, lock)


def settings_at_3141(lock: Optional[Mapping] = None) -> List[Setting]:
    """Parts A and V: the four settings at 3141 (SETTINGS_3141), with their roles and classes of record from the lock
    where it holds them."""
    return [_with_record(n, lock) for n in SETTINGS_3141]


# ---------------------------------------------------------------------------
# the classes (pure; planted numbers in the tests)

def spread_of(family: Mapping[str, float], wirings: Sequence[str] = ALL_WIRINGS) -> float:
    """The spread: the SD (ddof 1, E136's `_sd`) of the family's error over its eight wirings (NaN if any is
    missing)."""
    x = [family.get(w) for w in wirings]
    if any(v is None or not np.isfinite(float(v)) for v in x):
        return float('nan')
    return float(np.std(np.asarray(x, dtype=float), ddof=1))


def compare(arm: Mapping[str, float], family: Mapping[str, float], wirings: Sequence[str]) -> Optional[dict]:
    """The per-wiring changes from the family over `wirings` and their mean (None where a wiring is missing)."""
    ch = {}
    for w in wirings:
        a, b = arm.get(w), family.get(w)
        if a is None or b is None or not (np.isfinite(float(a)) and np.isfinite(float(b))):
            return None
        ch[w] = float(a) - float(b)
    return dict(changes=ch, change=float(np.mean(list(ch.values()))))


def is_worse(arm: Mapping[str, float], family: Mapping[str, float], spread: float) -> bool:
    """"Worse": the mean change from the family above the spread on T and on the eight wirings."""
    t, a = compare(arm, family, T_WIRINGS), compare(arm, family, ALL_WIRINGS)
    if t is None or a is None or not np.isfinite(spread):
        return False
    return t['change'] > spread and a['change'] > spread


def is_above(arm: Mapping[str, float], family: Mapping[str, float]) -> bool:
    """Above the family's (any amount) on T or on the eight wirings; "not above" is at or under it on both."""
    t, a = compare(arm, family, T_WIRINGS), compare(arm, family, ALL_WIRINGS)
    if t is None or a is None:
        return True
    return t['change'] > 0 or a['change'] > 0


def class_pair(uploaded_worse: bool, megamat_worse: bool, megamat_above: bool, kept: bool = False) -> str:
    """The classes under the rulings (pure; against the setting's reference of record). A setting kept by a hold
    (`kept`; holds_turn (i)): 'returns' where the control mixtures are not worse in megamat's units, 'turns' where they
    are. Any other: worse as uploaded and in megamat's units 'returns'; worse as uploaded and not above in megamat's
    units 'turns'; worse as uploaded and above within the spread a 'near-tie'; not worse as uploaded and worse in
    megamat's units PAYS_MEGAMAT_ONLY (the rulings, 20); worse under neither NOT_PAYING."""
    if kept:
        return TURNS if megamat_worse else RETURNS
    if uploaded_worse:
        if megamat_worse:
            return RETURNS
        return TURNS if not megamat_above else NEAR_TIE
    return PAYS_MEGAMAT_ONLY if megamat_worse else NOT_PAYING


def firmly(share: float) -> bool:
    """On CLASS_SHARE or more of the resamples."""
    return bool(np.isfinite(share) and share >= CLASS_SHARE)


def firmness(share: float) -> str:
    """The firmness word of a share (the rulings, firmness): 'at the threshold' within AT_THRESHOLD of CLASS_SHARE
    (either side), else 'firm' at CLASS_SHARE or more, else 'not firm'."""
    if not np.isfinite(share):
        return NOT_FIRM
    if abs(float(share) - CLASS_SHARE) <= AT_THRESHOLD:
        return AT_THE_THRESHOLD
    return FIRM if share >= CLASS_SHARE else NOT_FIRM


def order_alike(a: Mapping[str, float], b: Mapping[str, float]) -> Tuple[float, bool]:
    """Spearman's rho of the settings' changes under two readings (the names both hold with finite values), and
    whether it is at ORDER_LEVEL or more."""
    keys = [k for k in a if k in b and np.isfinite(float(a[k])) and np.isfinite(float(b[k]))]
    if len(keys) < 3:
        return float('nan'), False
    rho = float(pd.Series([float(a[k]) for k in keys]).rank().corr(pd.Series([float(b[k]) for k in keys]).rank()))
    return rho, bool(np.isfinite(rho) and rho >= ORDER_LEVEL)


def worse_on_resamples(arm: np.ndarray, family: np.ndarray, spread: float, wirings: Sequence[str] = ALL_WIRINGS,
                       on_all: bool = True) -> np.ndarray:
    """Per resample (rows of references x wirings arrays in `wirings` order), whether the arm is worse than the family:
    the mean change over T above the spread and, with `on_all`, over the eight wirings too (OPEN_POINTS share_wirings)."""
    arm, family = np.asarray(arm, dtype=float), np.asarray(family, dtype=float)
    ti = [list(wirings).index(w) for w in T_WIRINGS]
    d = arm - family
    t = d[:, ti].mean(axis=1) > spread
    return (t & (d.mean(axis=1) > spread)) if on_all else t


def above_on_resamples(arm: np.ndarray, family: np.ndarray, wirings: Sequence[str] = ALL_WIRINGS) -> np.ndarray:
    """Per resample, whether the arm is above the family's on T or on the eight wirings."""
    arm, family = np.asarray(arm, dtype=float), np.asarray(family, dtype=float)
    ti = [list(wirings).index(w) for w in T_WIRINGS]
    d = arm - family
    return (d[:, ti].mean(axis=1) > 0) | (d.mean(axis=1) > 0)


def classes_on_resamples(wu: np.ndarray, wm: np.ndarray, am: np.ndarray, kept: bool = False) -> np.ndarray:
    """`class_pair` on every resample (pure)."""
    return np.array([class_pair(bool(a), bool(b), bool(c), kept) for a, b, c in zip(wu, wm, am)], dtype=object)


def share_of(classes: np.ndarray, cls: str) -> float:
    c = np.asarray(classes, dtype=object)
    return float(np.mean(c == cls)) if len(c) else float('nan')


# ---------------------------------------------------------------------------
# the flies and the model under a reading (phase 2)

_C: Dict[object, object] = {}


def e137_lock() -> dict:
    if 'e137' not in _C:
        _C['e137'] = _E137().load_lock()
    return _C['e137']


def _bins(n_odors: int):
    """The breadth bins of a panel of `n_odors` (viki's `breadth_bins`; the APL16 edges where it is not implemented or
    refuses the size, as for the three dilutions (`breadth_bins` needs four odors): the sub-panels' references are on
    the strength parts, which read no bins)."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as P
    try:
        return D.breadth_bins(int(n_odors))
    except (NotImplementedError, ValueError):
        return P.APL16_BREADTH_EDGES


def _parts(views: Optional[Sequence[str]]):
    """The reference's parts of `views` (None: every part, the guard's every-view error)."""
    return _F().measure_parts(views)


def flies_reading(reading: str, units: Optional[str] = None, odors: Optional[Sequence[str]] = None,
                  views: Optional[Sequence[str]] = VIEWS):
    """The control mixtures' flies under one of this experiment's readings by E137 (E137's `reading_population` and
    `fly_reference` under its committed lock, the reading's E137 name (E137_NAME) and units, on `odors`, default the
    panel's, on the parts of `views`): (Population, TrialNoise, flies' populations, FlyReference)."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as P
    units = READING_UNITS[reading] if units is None else units
    od = tuple(D.panel_odors(CMIX)) if odors is None else tuple(odors)
    vk = None if views is None else tuple(views)
    k = ('flies', reading, units, od, vk)
    if k not in _C:
        pop, noise = _E137().reading_population(CMIX, E137_NAME.get(reading, reading), units, e137_lock())
        fps = P.fly_populations(pop)
        ref = P.fly_reference(fps, list(od), _bins(len(od)), parts=_parts(views))
        _C[k] = (pop, noise, fps, ref)
    return _C[k]


def record_flies(odors: Optional[Sequence[str]] = None, views: Optional[Sequence[str]] = VIEWS):
    """The control mixtures' flies as the classes of record read them (E136's `score_panels`: kcq.stage_readings'
    FlyCache, E134's `fly_side_read`, the breadth edges), on the parts of `views`: (the recorded population, the flies'
    populations, the FlyReference)."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    from kcq import stage_readings as R
    k = ('record_flies', tuple(odors) if odors is not None else None, None if views is None else tuple(views))
    if k not in _C:
        cache = _C.setdefault('flycache', R.FlyCache())
        fl = cache.get(CMIX_POP_KEY)
        fp, have = B.fly_side_read(fl)
        od = [o for o in (odors if odors is not None else have) if o in set(have)]
        ref = P.fly_reference(fp, od, B.breadth_edges(len(od)) if odors is None else _bins(len(od)),
                              parts=_parts(views))
        _C[k] = (fl, fp, ref)
    return _C[k]


def record_pops(runs: Mapping[str, object]) -> Dict[str, object]:
    """Per wiring the control mixtures' KC somata of a setting's runs on the record's path (E136's `score_panels`:
    kcq.stage_readings' `read_run` of the kc_soma stage at E136's seed index, the record's flies)."""
    from kcq import stage_readings as R
    lock = R.require_lock()
    cache = _C.setdefault('flycache', R.FlyCache())
    F = _F()
    out = {}
    for w, run in runs.items():
        rd = R.read_run(run, stages=['kc_soma'], lock=lock, flies=cache, seed_index=F.seed_index(w))
        out[w] = rd.populations[CMIX_POP_KEY]
    return out


def e137_pops(runs: Mapping[str, object], reading: str, noise: bool = True) -> Dict[str, object]:
    """Per wiring the control mixtures' KC somata of a setting's eight runs read as E137 reads a model under `reading`
    (E137's `read_model_panel`: the reading's curve on its flies, its criterion, its trial noise with `noise`; the
    seed index the wiring's place in the eight, as E137 and E136's `score_e137_beside`)."""
    pop, nz, _, _ = flies_reading(reading)
    ws = [w for w in ALL_WIRINGS]
    if [w for w in ws if w not in runs]:
        raise ValueError('E137 reads a setting on all eight wirings at once')
    pops = _E137().read_model_panel([runs[w] for w in ws], CMIX, pop, nz if noise else None)
    return dict(zip(ws, pops))


def errors_of(pops: Mapping[str, object], ref, every_view: bool = False) -> Dict[str, float]:
    """Per wiring a population's strength error against the flies' reference (hal's `wirings_as_flies`), or with
    `every_view` its error over every view the reference reads (the 'error' column; E136's guard)."""
    from kcq import population_fit as P
    ws = list(pops)
    tab = P.wirings_as_flies([pops[w] for w in ws], ref)
    col = 'error' if every_view else ('view_strength' if 'view_strength' in tab.columns else 'error')
    return {w: float(tab.iloc[i][col]) for i, w in enumerate(ws)}


def load_runs(s: Setting, F=None) -> Dict[str, object]:
    """A setting's eight saved control-mixture runs (RuntimeError if any is missing)."""
    out = {}
    for w in ALL_WIRINGS:
        r = load_setting_run(s, w, F)
        if r is None:
            raise RuntimeError(f'{s.name} {w}: the run is not saved')
        out[w] = r
    return out


def check_runs(lock: Mapping, s: Setting, runs: Mapping[str, object]) -> None:
    """Each run's files are the lock's inventory's (ValueError otherwise)."""
    inv = (lock.get('inventory') or {}).get(s.name) or {}
    for w, r in runs.items():
        want = (inv.get(w) or {}).get('digest')
        got = _E182().run_entry(r)['digest']
        if want != got:
            raise ValueError(f"{s.name} {w}: the run's files differ from the lock's inventory")


def reading_pops(runs: Mapping[str, object], reading: str) -> Dict[str, object]:
    """A setting's populations under a reading: the reading of record on the record's path (model_side_of_record (i):
    no trial noise), the others by E137's reader with their trial noise (the as-uploaded reading with noise is E137's
    own 'as_uploaded' in z)."""
    if reading == READING_OF_RECORD:
        return record_pops(runs)
    return e137_pops(runs, reading, noise=True)


def reading_ref(reading: str, odors: Optional[Sequence[str]] = None, views: Optional[Sequence[str]] = VIEWS):
    """The flies' reference of a reading (the record's for the reading of record), on the parts of `views`."""
    if reading == READING_OF_RECORD:
        return record_flies(odors, views)[2]
    return flies_reading(reading, odors=odors, views=views)[3]


def setting_errors(s: Setting, reading: str, lock: Mapping, F=None, runs: Optional[Mapping] = None,
                   odors: Optional[Sequence[str]] = None) -> Dict[str, float]:
    """Per wiring, a setting's control-mixture error on strength by odor under a reading (on `odors`, default the
    panel's eight)."""
    runs = load_runs(s, F) if runs is None else runs
    return errors_of(reading_pops(runs, reading), reading_ref(reading, odors))


# ---------------------------------------------------------------------------
# the resamples (E143's arithmetic on E143's draws, as E201 read them)

def cmix_draws(lock143: Optional[Mapping] = None) -> Tuple[np.ndarray, List[str]]:
    """E143's draws of the control mixtures' four flies (E143's `resamples` of its committed lock, the key
    'mixtures/cmix/on'; E201's), and the flies in E143's lock order."""
    M = _E143()
    lock143 = M.require_lock() if lock143 is None else lock143
    draws = M.resamples(lock143, N_BOOT, BOOT_SEED)
    return np.asarray(draws[CMIX_KEY]), list(M.lock_flies(lock143, CMIX_KEY))


def side_of(ref, model_views: Mapping[Tuple[str, str], Mapping[str, pd.Series]], flies_order: Sequence[str]):
    """E143's Side of the control mixtures from a reading's reference (the flies' strength parts in `flies_order`,
    all the flies' one-fly units) and the model's views ({(setting, wiring): {part: Series}}; hal's
    `reference_views`)."""
    M = _E143()
    frows, mrows = [], []
    for q, df in ref.parts.items():
        if q.split('/')[0] not in VIEWS:
            continue
        if set(map(str, df.index)) != set(map(str, flies_order)):
            raise ValueError(f"{q}: the reading's flies {sorted(df.index)} are not E143's {sorted(flies_order)}")
        for f in flies_order:
            frows.append(pd.DataFrame(dict(part=q, fly=str(f), entry=[str(c) for c in df.columns],
                                           value=df.loc[f].to_numpy(dtype=float), unit=float(ref.one_fly[q]))))
        for (nm, w), v in model_views.items():
            x = v[q]
            mrows.append(pd.DataFrame(dict(setting=nm, wiring=w, part=q, entry=[str(i) for i in x.index],
                                           value=x.to_numpy(dtype=float))))
    return M.side_from_tables('kc_soma/cmix/on', pd.concat(frows, ignore_index=True),
                              pd.concat(mrows, ignore_index=True))


def resampled_errors(ref, pops_by_setting: Mapping[str, Mapping[str, object]], draws: np.ndarray,
                     flies_order: Sequence[str]) -> Dict[str, np.ndarray]:
    """Per setting, (resamples + 1) x eight wirings: each wiring's strength error against each resample of the flies
    (E143's `boot_weights`, `side_errors`), the unresampled flies last."""
    from kcq import population_fit as P
    M = _E143()
    views = {(nm, w): P.reference_views(p, ref) for nm, pw in pops_by_setting.items() for w, p in pw.items()}
    sd = side_of(ref, views, flies_order)
    n = len(flies_order)
    W = np.vstack([M.boot_weights(n, np.asarray(draws)), np.full((1, n), 1.0 / n)])
    err = M.side_errors(sd, W, VIEWS)
    out = {}
    for nm in pops_by_setting:
        cols = [sd.rows.get_loc((nm, w)) for w in ALL_WIRINGS]
        out[nm] = err[:, cols]
    return out


# ---------------------------------------------------------------------------
# the lock

def lock_inputs() -> Dict[str, Path]:
    """Every input file the draft lock records with its sha256 (the runs apart: the inventory)."""
    f = dict(class_file_paths())
    for exp, names in ((E181, ('score_panels.csv', 'classes.json', 'lock.json')),
                       (E198, ('score_panels.csv', 'score_classes.csv', 'score.json', 'lock.json')),
                       (E201, ('panel_costs.csv', 'lock.json', 'classes.json')),
                       (E137, ('lock.json', 'rescore_scores.csv', 'readings_rates.csv', 'position_summary.csv',
                               'rise.csv')),
                       (E143, ('lock.json',)), (E168, ('lock.json', 'rulings.json'))):
        for n in names:
            f[f'{exp}_{n}'] = _res(exp, n)
    for c in ('E134_lock.json', 'E137_lock.json', 'E143_lock.json', 'E168_lock.json', 'E168_rulings.json',
              'E181_lock.json', 'E182_lock.json', 'E198_lock.json', 'E201_lock.json'):
        f[f'committed_{c}'] = H.HERE / 'experiments' / c
    for exp, rel in SECOND_BLOCK_FILES.items():
        f[f'{exp}_{rel.replace("/", "_")}'] = _res(exp, rel)
    f[f'{E192}_writeup_panels.csv'] = _res(E192, 'writeup_panels.csv')
    f['rulings'] = H.shared_dir() / RULINGS_NOTE
    f['note'] = H.shared_dir() / PLAN_NOTE
    return f


CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E137_heldout_readings.py', 'experiments/E136_stage_population_fit.py',
    'experiments/E143_megamat_fly_sampling.py', 'experiments/E182_pulse_classes_fly_sampling.py',
    'experiments/E201_pulse_falls_fly_sampling.py', 'experiments/E168_mixture_dilution_rise.py',
    'experiments/E197_gate_room.py', 'experiments/E175_flies_pulse_stages.py', 'kcq/stage_readings.py',
    'kcq/population_fit.py', 'data_prep/stage_population_data.py')

IN_VIEW = ("the planner's probe, on raw counts and not of record (notes/E203_entry_planner.md: six settings' saved spike "
           "counts, E181's score_panels.csv and E137's readings_rates.csv): in session z the control flies' mixtures "
           "read 0.39, 0.40 and 0.87 of the panel's mean response rate (at -2, -1 and 0); in megamat's units 0.70, "
           "1.01 and 1.27; the family at the flies' pulses 0.61, 1.27 and 1.49; the depletion at 0.03 differs from "
           "the family mostly at 1o3ol: 1.40 against 1.67, where the flies read 1.99 in megamat's units and 2.70 in "
           "session z; by that arithmetic the depletion at 0.03 stays further than the family in both units")


def definitions() -> dict:
    """The definitions under the rulings (their section 5 holds where it differs from the entry)."""
    return dict(
        settings=("29 (RULED_SETTINGS): every setting of the stage fit (E136), the ladder and cells read with it (E139, "
                  "E174), the line at the flies' pulses (E175 to E178, E181, E198) and the per-glomerulus settings read "
                  "on the panels (E192, E193, E195) with saved control-mixture runs on all eight wirings whose class of "
                  "record names the control mixtures as paying, as a near-tie 'worse' or as kept by a setting that "
                  "holds, with the family and the fitted model at each pulse; 26 classed, the family at each pulse and "
                  "the fitted model at the flies' pulses references only; settings with the same runs read once"),
        readings=dict(of_record=dict(reading=READING_OF_RECORD, units='z', words="each stimulus's first block, Remy's "
                                     "session z (olfdb dataset 8 as uploaded), the model on the record's path (no "
                                     "trial noise)"),
                      megamat_units=dict(reading=READING_MEGAMAT, units='noise', words="the same trials in "
                                         "baseline-noise units on megamat's footing at megamat's soma criterion, the "
                                         "flies' trial noise on the model"),
                      beside=[dict(reading=r, units=READING_UNITS[r], e137=E137_NAME[r]) for r in READINGS_BESIDE],
                      every_view=dict(readings=list(GUARD_READINGS), words="the every-view error (E136's guard), "
                                      "with its own spread, beside, in no class and no letter")),
        model_side=("as E137 reads a model under each reading, with that reading's curve, criterion and trial noise; at "
                    "the flies' pulses the somata as spike counts (E175's reading); the reading of record on the "
                    "record's path; as uploaded with the trial noise (E137's own as-uploaded reading) beside"),
        spread="per reading and pulse, the SD (ddof 1) of the family's error over its eight wirings",
        reference=("the reference of record: the fitted model at the same pulse for the five of "
                   "RULED_FITTED_REFERENCE, the family for the others; the change from the family beside"),
        worse="above its reference of record's by more than the (family's) spread, on T and on the eight wirings",
        returns="worse under both readings", turns=("worse as uploaded and not above its reference's in megamat's "
                                                    "units, on T and on the eight wirings"),
        near_tie='worse as uploaded and above in megamat\'s units within the spread',
        holds=("a hold returns where the control mixtures are not worse in megamat's units, and turns where they are"),
        pays_megamat_only="not worse as uploaded, worse in megamat's units",
        not_worse_either='not worse as uploaded nor in megamat\'s units',
        firmly=(f"on {CLASS_SHARE} or more of E201's resamples of the four flies; 'at the threshold' within "
                f"{AT_THRESHOLD} of it, else 'not firm'"),
        order_alike=(f"Spearman's rho of the settings' mean changes over T from the family, as uploaded against "
                     f"megamat's units, {ORDER_LEVEL} or more at each pulse, over every setting but the family; the "
                     f"pooled rho and the eight wirings' beside"),
        leads=("named as such (rule 4): one stimulus's two strength entries put at the values of the setting's "
               "reference of record (E197's arithmetic); the five components alone and the three dilutions alone; "
               "the mixtures over the components; the rise with E168's allowance"),
        other_panels=("for the four settings at 3141: the APL16 somata on the 13 odors at matched concentrations "
                      "(megamat's 12 and B-myr), with APL on and off, the curve of record set on all 16; validation2's "
                      "sets i and j on their own odors, a scale per fly (E199's reader); each with its own spread "
                      "(experiments/E203_other_panels.py); leads on all the flies, with no share"),
        in_view=IN_VIEW)


def step0_files() -> Dict[str, Path]:
    return {n: results_dir() / n for n in ('step0_candidates.csv', 'step0_inventory.csv', 'step0_settings.csv',
                                           'step0.json', 'step0_scope_survey.csv')}


def survey_summary() -> List[dict]:
    """The scope survey's rows in brief (experiment, in the candidates, settings on the eight wirings, records naming
    the control mixtures by role), [] before `part_survey`."""
    p = step0_files()['step0_scope_survey.csv']
    if not p.exists():
        return []
    d = pd.read_csv(p)
    cols = ['experiment', 'in_candidates', 'n_on_eight_wirings', 'n_records_naming_cmix'] + [
        c for c in d.columns if c.startswith('n_records_') and c != 'n_records_naming_cmix']
    return json.loads(d[cols].to_json(orient='records'))


def lock_contents(log=print) -> dict:
    """The final lock under the rulings (notes/E203_rulings.md section 6, item 9): status final; the definitions and
    outcomes under the rulings (their section 5's block); the 29 settings with their reference of record and `classed`;
    `not_read`; each open point with its ruling, the added rulings and disco's choices; the readings, wirings,
    tolerances and step I's three tiers; the inventory and every input's sha256; `in_view` extended by the rulings'
    last section. No error under any reading is read: step 0's files are read back."""
    s0 = _read_json(step0_files()['step0.json'])
    if not s0:
        raise RuntimeError('step 0 first (--part step0)')
    bad = check_ruled(s0['settings'], s0.get('settings_detail') or [])
    if bad:
        raise RuntimeError(f"step 0's settings are not the rulings' 29: {bad}")
    inv = s0['inventory']
    M = _E143()
    lk143 = M.require_lock()
    c181 = _read_json(_res(E181, 'classes.json'))
    note = H.shared_dir() / RULINGS_NOTE
    rec = dict(
        experiment=EXPERIMENT, step='lock',
        status=f'final: under the rulings ({RULINGS_NOTE}; planned by {RULINGS_PLANNER}), before step I',
        script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, note=PLAN_NOTE,
        rulings=dict(note=RULINGS_NOTE, planner=RULINGS_PLANNER,
                     sha256=_sha256_file(note) if note.exists() else None,
                     applied="sections 1 to 3, 5 and 6 (section 2, disco's choices, recorded for parts A and V)"),
        commits=_commits(), definitions=definitions(), definitions_and_outcomes_under_the_rulings=WITH_RULINGS_BLOCK,
        settings=list(s0['settings']), references=dict(family=FAMILY_AT, fitted=FITTED_AT),
        settings_detail=list(s0['settings_detail']), n_settings=len(s0['settings']),
        n_classed=sum(bool(d['classed']) for d in s0['settings_detail']),
        within_limit=within_limit(s0['settings']), unclassed=list(UNCLASSED),
        read_against_the_fitted_model=list(RULED_FITTED_REFERENCE),
        not_read=dict(experiments=list(NOT_READ), words=("the settings of E141, E142, E144, E145, E149, E161, E163, "
                                                         "E167 and E171 whose classes name the control mixtures (the "
                                                         "scope survey); (a) and (h) say 'among the settings read'")),
        settings_at_3141=list(SETTINGS_3141), filter_counts=s0['filter_counts'], scope_survey=survey_summary(),
        readings=list(READINGS), reading_units=READING_UNITS, e137_names=E137_NAME,
        reading_of_record=READING_OF_RECORD, reading_megamat=READING_MEGAMAT, readings_beside=list(READINGS_BESIDE),
        guard_readings=list(GUARD_READINGS), t_wirings=list(T_WIRINGS), all_wirings=list(ALL_WIRINGS),
        views=list(VIEWS),
        thresholds=dict(class_share=CLASS_SHARE, at_threshold=AT_THRESHOLD, order_level=ORDER_LEVEL,
                        identity_tol=IDENTITY_TOL, e201_share_tol=E201_SHARE_TOL, e137_tol=E137_TOL,
                        spread_tol=SPREAD_TOL, max_settings=MAX_SETTINGS),
        seeds=dict(n_boot=N_BOOT, boot_seed=BOOT_SEED, e143_lock_sha256=lk143.get('sha256'),
                   cmix_flies=list(M.lock_flies(lk143, CMIX_KEY))),
        step_i=dict(tiers=STEP_I_TIERS, stop_rule=STOP_RULE,
                    e181_e198='every setting of E181 and E198 read on the control mixtures: its error per wiring '
                              'from their score_panels.csv within IDENTITY_TOL (tier 1)',
                    spreads_of_record={p: float(c181['spreads'][p][CMIX_KEY]) for p in PULSES},
                    e201_shares=E201_SHARES, e137_family=E137_FAMILY,
                    second_block_of_record={k: list(v) for k, v in SECOND_BLOCK_OF_RECORD.items()},
                    tier3=("every other classed setting's as-uploaded change against its reference of record "
                           "returns its class file's within IDENTITY_TOL (E136-style records on T; E193's and E195's "
                           "on the eight; E192's from its writeup_panels.csv, its class file holding none)")),
        outcomes=OUTCOMES, with_b=WITH_B, outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE_OUTCOMES),
        apl16_matched_odors=list(APL16_MATCHED_ODORS), apl16_unmatched=list(APL16_UNMATCHED),
        open_points=ruled_open_points(), added_rulings=ADDED_RULINGS, parts_a_v_choices=DISCO_CHOICES,
        in_view=[IN_VIEW, IN_VIEW_RULINGS], holds=list(HOLDS), concentrations=H.APPROX_CONC_NOTE,
        inventory=inv, files=_file_record(lock_inputs()), step0_files=_file_record(step0_files()),
        code_files=_file_record({c: H.HERE / c for c in CODE_FILES}), host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already in results/ (the lock comes before step I)."""
    found = []
    for pat in ('step_i*', 'part_m*', 'part_e*', 'score*', 'part_a*', 'part_v*'):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E203_lock.json, the same bytes); refuses any statistic
    written before it, and a different existing lock unless it is a draft (a draft may be rewritten until the final
    lock). Then commit the copy."""
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    rec = lock_contents(log=log)
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('sha256') == rec['sha256']:
            log(f'{old_p} exists with these contents: not rewritten')
            return old
        if not str(old.get('status', '')).startswith('DRAFT'):
            raise RuntimeError(f'{old_p} exists, is final and differs: the lock is not rewritten')
        log(f'{old_p} is a draft: rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} first')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings, wirings, tolerances, thresholds and step I's targets are the lock's (ValueError)."""
    bad = []
    if lock.get('readings') != list(READINGS) or lock.get('reading_units') != READING_UNITS:
        bad.append('readings')
    if lock.get('t_wirings') != list(T_WIRINGS) or lock.get('all_wirings') != list(ALL_WIRINGS):
        bad.append('wirings')
    th = lock.get('thresholds') or {}
    if (th.get('class_share'), th.get('at_threshold'), th.get('order_level'), th.get('identity_tol'),
            th.get('e201_share_tol'), th.get('e137_tol'), th.get('spread_tol'), th.get('max_settings')) != (
            CLASS_SHARE, AT_THRESHOLD, ORDER_LEVEL, IDENTITY_TOL, E201_SHARE_TOL, E137_TOL, SPREAD_TOL, MAX_SETTINGS):
        bad.append('thresholds')
    sd = lock.get('seeds') or {}
    if (sd.get('n_boot'), sd.get('boot_seed')) != (N_BOOT, BOOT_SEED):
        bad.append('seeds')
    si = lock.get('step_i') or {}
    if si.get('e201_shares') != E201_SHARES or si.get('e137_family') != E137_FAMILY:
        bad.append('step I')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if [n for n in lock.get('settings') or [] if n not in CANDIDATE_BY_NAME]:
        bad.append('settings')
    if not str(lock.get('status', '')).startswith('DRAFT'):
        if list(lock.get('settings') or []) != list(RULED_SETTINGS):
            bad.append("settings (not the rulings' 29)")
        if sorted(lock.get('read_against_the_fitted_model') or []) != sorted(RULED_FITTED_REFERENCE) or sorted(
                lock.get('unclassed') or []) != sorted(UNCLASSED):
            bad.append('references and classed')
        if {p.get('id'): p.get('ruling') for p in lock.get('open_points') or []} != {k: v[0] for k, v in
                                                                                    RULINGS.items()}:
            bad.append('rulings')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def changed_inputs(lock: Mapping) -> List[str]:
    """The lock's input files whose sha256 has changed since (the planner's note aside)."""
    out = []
    for name, e in (lock.get('files') or {}).items():
        if name == 'note' or e.get('sha256') is None:
            continue
        p = _abs(e['path'])
        if not p.exists() or _sha256_file(p) != e['sha256']:
            out.append(name)
    return out


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None,
                 final: bool = False) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` its inputs unchanged and the code's constants the lock's; with `final` not a draft
    (steps I, M, E and the score need the final lock). PermissionError / ValueError otherwise."""
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not _E137()._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    lock = json.loads(copy.read_text())
    if lock.get('sha256') != lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if final and str(lock.get('status', '')).startswith('DRAFT'):
        raise PermissionError(f'{copy.name} is a draft: the open points wait on a planning ruling (phase 2)')
    if check:
        ch = changed_inputs(lock)
        if ch:
            raise ValueError(f'inputs changed since the lock: {ch}')
        check_lock_constants(lock)
    return lock


def provenance(part: str, lock: Mapping, t0: float, **extra) -> None:
    _write_json(results_dir() / f'provenance_{part}.json', dict(
        part=part, script=SCRIPT, lock_sha256=lock.get('sha256'),
        code_files={c: _sha256_file(H.HERE / c) for c in CODE_FILES}, seconds=round(time.time() - t0, 1),
        threads=os.environ.get('OMP_NUM_THREADS'), host=_host(), time=_now(), **_commits(), **extra))


# ---------------------------------------------------------------------------
# step 0

def part_step0(log=print) -> dict:
    """Step 0: the candidates' classes of record, the inventory of their saved control-mixture runs on the eight
    wirings, and the settings by the filter as ruled, each with its reference of record and `classed`
    (step0_candidates.csv, step0_inventory.csv, step0_settings.csv, step0.json). It stops, writing nothing, unless it
    gives the rulings' 29 (RULED_SETTINGS, RULED_FITTED_REFERENCE, UNCLASSED). Every run is loaded once for its files;
    no error is read under any reading."""
    t0 = time.time()
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist ({found[:3]}): step 0 comes first')
    docs = load_class_docs()
    inv = inventory(log=log)
    rows = candidate_rows(docs, inv)
    settings = select_settings(rows)
    counts = filter_counts(rows)
    detail = settings_detail(rows, settings)
    bad = check_ruled(settings, detail)
    if bad:
        raise RuntimeError(f"step 0 does not give the rulings' 29 settings (nothing written): {bad}")
    irows = []
    for nm, d in inv.items():
        for w in ALL_WIRINGS:
            e = d.get(w) or {}
            irows.append(dict(name=nm, wiring=w, saved=not e.get('missing'), tag=e.get('tag'),
                              source=e.get('source'), dirs='; '.join(e.get('dirs') or []), n_files=len(e.get('files') or {}),
                              digest=e.get('digest'), pulse_s=e.get('pulse_s'), pulse_recorded=e.get('pulse_recorded'),
                              n_kcs=e.get('n_kcs'), n_stimuli=e.get('n_stimuli'), cmix_stimuli=e.get('cmix_stimuli')))
    write_csv(rows, 'step0_candidates.csv')
    write_csv(pd.DataFrame(irows), 'step0_inventory.csv')
    write_csv(pd.DataFrame([dict(d, same_runs_as='; '.join(f"{x['name']} ({x['record']})" for x in d['same_runs_as']))
                            for d in detail]), 'step0_settings.csv')
    rec = dict(experiment=EXPERIMENT, part='step0', time=_now(), host=_host(), settings=settings,
               n_settings=len(settings), within_limit=within_limit(settings), max_settings=MAX_SETTINGS,
               ruled=dict(settings=list(RULED_SETTINGS), fitted_reference=list(RULED_FITTED_REFERENCE),
                          unclassed=list(UNCLASSED), matches=True),
               settings_detail=detail, filter_counts=counts,
               candidates=json.loads(rows.to_json(orient='records')), inventory=inv,
               no_error_read=("step 0 loads each run once for its files' sha256, its pulse and its stimuli; no "
                              "error, change or class is computed under any reading"),
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(step0_files()['step0.json'], rec)
    log(f'step 0: {len(settings)} settings, the rulings\' 29, {sum(bool(d["classed"]) for d in detail)} '
        f'classed, {time.time() - t0:.0f} s')
    return rec


# ---------------------------------------------------------------------------
# step 0's survey of the wider scope (file listings and class records only)

SURVEY_SINCE = 136          # the stage fit (E136)


def _walk_records(obj, path: Tuple[str, ...] = ()) -> Iterator[Tuple[Tuple[str, ...], Mapping]]:
    """Every dict in a loaded class file that holds a 'cls' and the held-out panels ('panel_worse' or 'panels')."""
    if isinstance(obj, Mapping):
        if 'cls' in obj and ('panel_worse' in obj or 'panels' in obj):
            yield path, obj
        for k, v in obj.items():
            yield from _walk_records(v, path + (str(k),))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_records(v, path + (str(i),))


def survey_roles(doc) -> Dict[str, Dict[str, str]]:
    """Per record path of a loaded class file, the control mixtures' role there (pure; E136-style records only):
    {'/'.join(path): {'cls': ..., 'role': ...}} for the records with a role."""
    out = {}
    for path, rec in _walk_records(doc):
        r = dict(found=True, cls=rec.get('cls'), panel_worse=list(rec.get('panel_worse') or []),
                 near_ties=[str(n) for n in (rec.get('near_ties') or []) if CMIX in str(n)],
                 cmix=_cmix_of(rec.get('panels')))
        role = cmix_role(r)
        if role:
            out['/'.join(path)] = dict(cls=str(rec.get('cls')), role=role)
    return out


def mixture_settings(folder: Path) -> Dict[str, List[str]]:
    """The settings with saved mixture runs in one archive folder (its run.json files, three levels deep at most; a tag's
    last '_' part its wiring): {setting tag: wirings}."""
    by: Dict[str, set] = {}
    for p in list(folder.glob('*_run.json')) + list(folder.glob('*/*_run.json')) + list(folder.glob('*/*/*_run.json')):
        t = p.name[:-len('_run.json')]
        if 'mixtures' not in t:
            continue
        base, _, w = t.rpartition('_')
        if w in ALL_WIRINGS:
            by.setdefault(f'{p.parent.relative_to(folder)}/{base}'.lstrip('./'), set()).add(w)
    return {k: sorted(v) for k, v in by.items()}


def part_survey(log=print) -> pd.DataFrame:
    """Step 0, beside the candidates: every experiment since the stage fit with saved mixture runs in the model-output
    archive, the settings among them with runs on the eight wirings, and the records of its class files (results/*.json)
    that name the control mixtures (E136-style records; a setting may be counted under more than one record).
    step0_scope_survey.csv. No run is loaded and no error is read."""
    root = H.shared_dir() / 'data' / 'model_outputs'
    cand_src = sorted({s.source for s in CANDIDATES})
    rows = []
    for d in sorted(root.glob('E*_*')):
        num = d.name[1:].split('_')[0]
        if not num.isdigit() or int(num) < SURVEY_SINCE or not d.is_dir():
            continue
        ms = mixture_settings(d)
        n8 = [k for k, v in ms.items() if len(v) == len(ALL_WIRINGS)]
        roles: Dict[str, Dict[str, str]] = {}
        for f in sorted((H.shared_dir() / 'results' / d.name).glob('*.json')):
            if f.name.startswith(('lock', 'provenance', 'rulings', 'identity')):
                continue
            try:
                doc = json.loads(f.read_text())
            except (OSError, ValueError):
                continue
            roles.update({f'{f.name}:{k}': v for k, v in survey_roles(doc).items()})
        cnt = {r: sum(1 for v in roles.values() if v['role'] == r) for r in ROLES}
        rows.append(dict(experiment=d.name, in_candidates=f'E{num}' in cand_src, n_mixture_settings=len(ms),
                         n_on_eight_wirings=len(n8), n_records_naming_cmix=len(roles),
                         **{f'n_records_{r.replace(" ", "_")}': c for r, c in cnt.items()},
                         settings_on_eight='; '.join(sorted(n8))[:2000],
                         records='; '.join(sorted(f"{k} ({v['cls']}, {v['role']})" for k, v in roles.items()))[:4000]))
        log(f'survey: {d.name}: {len(n8)} settings on eight wirings, {len(roles)} records naming the control mixtures')
    df = pd.DataFrame(rows)
    write_csv(df, 'step0_scope_survey.csv')
    return df


# ---------------------------------------------------------------------------
# step I (phase 2): the identities

def e181_e198_values(names: Sequence[str]) -> Dict[str, Dict[str, float]]:
    """E181's and E198's control-mixture errors of record per wiring (their score_panels.csv, strength), by this
    experiment's names: E181's arms and references ('E181:<arm>@record', 'E175:family@record', ...), E198's
    accommodation at 3141."""
    t181 = pd.read_csv(_res(E181, 'score_panels.csv'))
    t198 = pd.read_csv(_res(E198, 'score_panels.csv'))
    by = {}
    for t in (t181, t198):
        x = t[(t['panel'] == CMIX) & (t['condition'] == 'on') & t['wiring'].isin(ALL_WIRINGS)]
        if 'views' in x:
            x = x[x['views'].astype(str) == 'strength']
        for r in x.itertuples():
            pulse = getattr(r, 'pulse', FLIES) if isinstance(getattr(r, 'pulse', None), str) else FLIES
            by.setdefault((str(r.arm), pulse), {})[str(r.wiring)] = float(r.error)
    out = {}
    names_of = {
        'family@flies': ('E175:family@record', FLIES), 'fitted@flies': ('E175:fitted@record', FLIES),
        'fitted-dep0.01@flies': ('E177:fitted-dep0.01@record', FLIES), f'{CELL}@flies': (f'E178:{CELL}@record', FLIES),
        'family@0.5s': ('family', HALF), 'fitted@0.5s': ('A1', HALF),
        f'{CELL}-a500t@flies': (f'E198:{CELL}-a500t@record', FLIES),
        'fitted-dep0.01-ceil3@0.5s': ('E181:fitted-dep0.01-ceil3-p05@record', HALF)}
    for nm in names:
        s = CANDIDATE_BY_NAME[nm]
        key = names_of.get(nm, (f'E181:{s.arm}@record', s.pulse))
        if key in by:
            out[nm] = by[key]
    return out


def identity_rows(ours: Mapping[str, Mapping[str, float]], theirs: Mapping[str, Mapping[str, float]],
                  tol: float, what: str, tier: int = 1) -> List[dict]:
    """Per name and wiring, our value against the record's within `tol` (pure)."""
    rows = []
    for nm, tv in theirs.items():
        for w, v in tv.items():
            o = (ours.get(nm) or {}).get(w)
            d = abs(float(o) - float(v)) if o is not None and np.isfinite(float(o)) else float('nan')
            rows.append(dict(tier=tier, identity=what, name=nm, wiring=w, ours=o, of_record=v, abs_diff=d,
                             passed=bool(np.isfinite(d) and d <= tol)))
    return rows


def e137_values(reading: str, units: str) -> Dict[str, Dict[str, float]]:
    """E137's re-score of the family (its groups 'fitted' and 'held') at the control mixtures under one of its readings
    and units, with the trial noise, per wiring and 'mean' (rescore_scores.csv, strength): {'family fitted': ...,
    'family held': ...}."""
    t = pd.read_csv(_res(E137, 'rescore_scores.csv'))
    x = t[(t['panel'] == CMIX) & t['group'].isin(['fitted', 'held']) & (t['reading'] == reading)
          & (t['units'] == units) & t['noise'].astype(bool)]
    return {f'family {g}': {str(r.wiring): float(r.view_strength) for r in y.itertuples()
                            if str(r.wiring) in ALL_WIRINGS + ('mean',)} for g, y in x.groupby('group')}


def second_block_values(names: Sequence[str]) -> Dict[str, Dict[str, float]]:
    """E136's, E139's and E174's errors of record against the components' second block (their score_panels_e137.csv,
    'strength' rows, every wiring) of the settings of SECOND_BLOCK_OF_RECORD among `names`."""
    out = {}
    for nm in names:
        if nm not in SECOND_BLOCK_OF_RECORD:
            continue
        exp, arm = SECOND_BLOCK_OF_RECORD[nm]
        t = pd.read_csv(_res(exp, SECOND_BLOCK_FILES[exp]))
        x = t[(t['arm'].astype(str) == arm) & (t['panel'] == CMIX) & (t['reading'] == 'components_second_block')
              & (t['views'].astype(str) == 'strength') & t['wiring'].isin(ALL_WIRINGS)]
        out[nm] = {str(r.wiring): float(r.error) for r in x.itertuples()}
    return out


def record_change(s: Setting, docs: Mapping[str, Mapping]) -> Optional[dict]:
    """A classed setting's change of record at the control mixtures against its reference of record (tier 3): E136-style
    records the mean over T ('basis' 'T'), E193's and E195's over the eight wirings ('eight'); E192's pairs, whose
    class file holds no change, from E192's writeup_panels.csv (the pair's errors less its base's, strength, over the
    eight). None where no change of record is held."""
    rec = class_record(s, docs)
    if not rec or not rec.get('found'):
        return None
    if rec['source'] == 'E192':
        pair, base = E192_WRITEUP[rec['key']]
        t = pd.read_csv(_res(E192, 'writeup_panels.csv'))
        t = t[(t['key'] == CMIX_KEY) & (t['views'].astype(str) == 'strength')]
        a = t[t['name'] == pair].set_index('wiring')['error'].reindex(ALL_WIRINGS)
        b = t[t['name'] == base].set_index('wiring')['error'].reindex(ALL_WIRINGS)
        d = (a - b).to_numpy(dtype=float)
        if not np.isfinite(d).all():
            return None
        return dict(change=float(d.mean()), basis='eight', source=f"{E192} writeup_panels.csv ({pair} less {base})",
                    change_t=float(d[[ALL_WIRINGS.index(w) for w in T_WIRINGS]].mean()))
    cm = rec.get('cmix') or {}
    if not cm.get('complete') or cm.get('change') is None:
        return None
    basis = 'eight' if rec['source'] in ('E193', 'E195') else 'T'
    exp, f = CLASS_FILES[rec['source']]
    return dict(change=float(cm['change']), basis=basis, source=f'{exp} {f} ({rec["key"]})')


def change_on(arm: Mapping[str, float], ref: Mapping[str, float], basis: str) -> Optional[float]:
    c = compare(arm, ref, T_WIRINGS if basis == 'T' else ALL_WIRINGS)
    return None if c is None else c['change']


def tier3_rows(changes: Mapping[str, Optional[dict]], ours: Mapping[str, Optional[float]]) -> List[dict]:
    """Tier 3 (pure): per setting its change of record against ours on the record's basis within IDENTITY_TOL; a
    setting with no change of record is listed as such and passes (nothing to return)."""
    rows = []
    for nm, rc in changes.items():
        if rc is None:
            rows.append(dict(tier=3, identity='change of record against the reference of record', name=nm, wiring='-',
                             ours=ours.get(nm), of_record=None, abs_diff=None, passed=True,
                             note='no change of record in its class file'))
            continue
        o = ours.get(nm)
        d = abs(float(o) - rc['change']) if o is not None and np.isfinite(float(o)) else float('nan')
        rows.append(dict(tier=3, identity='change of record against the reference of record', name=nm,
                         wiring=rc['basis'], ours=o, of_record=rc['change'], abs_diff=d,
                         passed=bool(np.isfinite(d) and d <= IDENTITY_TOL), note=rc['source']))
    return rows


def tiers_of(tab: pd.DataFrame) -> dict:
    """The tiers' verdicts from step I's rows (pure): 'tier1' and 'tier2' passed, 'not_classed' (tier 3's failures),
    'outcome' ('z' where tier 1 fails), 'stopped' (tier 2 fails: before part M, for a ruling, with no letter)."""
    t1 = bool(len(tab[tab['tier'] == 1])) and bool(tab[tab['tier'] == 1]['passed'].all())
    t2 = bool(tab[tab['tier'] == 2]['passed'].all()) if len(tab[tab['tier'] == 2]) else False
    nc = sorted(set(tab[(tab['tier'] == 3) & ~tab['passed'].astype(bool)]['name']))
    return dict(tier1=t1, tier2=t2, not_classed=nc, passed=bool(t1 and t2), outcome=None if t1 else 'z',
                stopped=bool(t1 and not t2))


def part_step_i(log=print) -> dict:
    """Step I in three tiers (under the final lock; the rulings, section 6). Tier 1 (the entry's; a failure is (z)):
    E181's and E198's control-mixture errors on every wiring as uploaded on the record's path within IDENTITY_TOL, the
    two spreads of record within SPREAD_TOL, E201's three shares within E201_SHARE_TOL, E137's family values (both
    groups, the first and the second block, with the trial noise) on every wiring within E137_TOL. Tier 2 (added; a
    failure stops before part M with no letter): E137's reader as uploaded without noise against the record's path for
    every setting tier 1 reads; E137's as-uploaded family values with noise, both groups; the second-block errors of
    SECOND_BLOCK_OF_RECORD against score_panels_e137.csv. Tier 3 (soft): every other classed setting's as-uploaded
    change against its reference of record returns its class file's within IDENTITY_TOL, else it is not classed."""
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock(final=True)
    names = list(lock['settings'])
    detail = {d['name']: d for d in lock['settings_detail']}
    theirs = e181_e198_values(names)
    runs_of: Dict[str, Dict[str, object]] = {}
    with e136() as F:
        for nm in names:
            s = CANDIDATE_BY_NAME[nm]
            runs_of[nm] = load_runs(s, F)
            check_runs(lock, s, runs_of[nm])
    rec_err = {nm: errors_of(record_pops(runs_of[nm]), reading_ref(READING_OF_RECORD)) for nm in names}
    log(f'step I: every setting read as uploaded ({time.time() - t0:.0f} s)')
    # tier 1
    rows = identity_rows(rec_err, theirs, IDENTITY_TOL, "E181's and E198's errors as uploaded", tier=1)
    c181 = _read_json(_res(E181, 'classes.json'))
    spreads = {}
    for p in PULSES:
        sp = spread_of(rec_err[FAMILY_AT[p]])
        of = float(c181['spreads'][p][CMIX_KEY])
        spreads[p] = sp
        rows.append(dict(tier=1, identity='the spread of record', name=FAMILY_AT[p], wiring='SD over eight', ours=sp,
                         of_record=of, abs_diff=abs(sp - of), passed=bool(abs(sp - of) <= SPREAD_TOL)))
    draws, order = cmix_draws()
    ref_u = reading_ref(READING_OF_RECORD)
    fam = FAMILY_AT[FLIES]
    rs = resampled_errors(ref_u, {nm: record_pops(runs_of[nm]) for nm in list(E201_SHARES) + [fam]}, draws, order)
    sp_f = spread_of({w: rs[fam][-1, i] for i, w in enumerate(ALL_WIRINGS)})
    shares = {nm: float(np.mean(worse_on_resamples(rs[nm][:-1], rs[fam][:-1], sp_f, on_all=False)))
              for nm in E201_SHARES}
    for nm, q in E201_SHARES.items():
        rows.append(dict(tier=1, identity="E201's shares", name=nm, wiring='T', ours=shares[nm], of_record=q,
                         abs_diff=abs(shares[nm] - q), passed=bool(abs(shares[nm] - q) <= E201_SHARE_TOL)))
    runs134 = {g: {w: R.load_step3_run(f'mixtures_{g}_{w}') for w in ALL_WIRINGS} for g in ('fitted', 'held')}
    for reading in E137_FAMILY:
        ours = {}
        for g, runs in runs134.items():
            e = errors_of(e137_pops(runs, reading, noise=True), reading_ref(reading))
            ours[f'family {g}'] = dict(e, mean=float(np.mean(list(e.values()))))
        rows += identity_rows(ours, e137_values(reading, 'noise'), E137_TOL, f"E137's family under {reading}", tier=1)
    log(f'step I: tier 1 read ({time.time() - t0:.0f} s)')
    # tier 2
    no_noise = {nm: errors_of(e137_pops(runs_of[nm], READING_UPLOADED_NOISE, noise=False),
                              reading_ref(READING_UPLOADED_NOISE)) for nm in theirs}
    rows += identity_rows(no_noise, {nm: rec_err[nm] for nm in theirs}, IDENTITY_TOL,
                          "E137's reader as uploaded without noise against the record's path", tier=2)
    ours = {}
    for g, runs in runs134.items():
        e = errors_of(e137_pops(runs, READING_UPLOADED_NOISE, noise=True), reading_ref(READING_UPLOADED_NOISE))
        ours[f'family {g}'] = dict(e, mean=float(np.mean(list(e.values()))))
    rows += identity_rows(ours, e137_values('as_uploaded', 'z'), E137_TOL,
                          "E137's as-uploaded family with the trial noise", tier=2)
    sb_rec = second_block_values(names)
    sb = {nm: errors_of(e137_pops(runs_of[nm], 'components_second_block', noise=True),
                        reading_ref('components_second_block')) for nm in sb_rec}
    rows += identity_rows(sb, sb_rec, IDENTITY_TOL, "the second block of record (score_panels_e137.csv)", tier=2)
    log(f'step I: tier 2 read ({time.time() - t0:.0f} s)')
    # tier 3
    docs = load_class_docs()
    t3 = [nm for nm in names if detail[nm].get('classed') and nm not in theirs]
    rcs = {nm: record_change(CANDIDATE_BY_NAME[nm], docs) for nm in t3}
    ours3 = {nm: (change_on(rec_err[nm], rec_err[detail[nm]['reference_name']], rcs[nm]['basis'])
                  if rcs[nm] else change_on(rec_err[nm], rec_err[detail[nm]['reference_name']], 'T')) for nm in t3}
    rows += tier3_rows(rcs, ours3)
    tab = pd.DataFrame(rows)
    write_csv(tab, 'step_i.csv')
    v = tiers_of(tab)
    rec = dict(v, tiers=STEP_I_TIERS, n=int(len(tab)), failed=tab[~tab['passed'].astype(bool)].to_dict(orient='records'),
               spreads=spreads, e201_shares=shares, stop_rule=STOP_RULE, lock_sha256=lock['sha256'], time=_now(),
               host=_host())
    _write_json(results_dir() / 'step_i.json', rec)
    provenance('step_i', lock, t0)
    log(f"step I: tier 1 {'passed' if v['tier1'] else 'FAILED: outcome (z)'}; tier 2 "
        f"{'passed' if v['tier2'] else 'FAILED: stops for a ruling'}; not classed {v['not_classed']}")
    return rec


def require_step_i() -> dict:
    """Step I's record, refusing where tier 1 failed ((z)) or tier 2 stopped it for a ruling."""
    rec = _read_json(results_dir() / 'step_i.json')
    if not rec:
        raise PermissionError('step I first (--part stepI)')
    if not rec.get('tier1'):
        raise PermissionError('step I tier 1 failed: the entry ends with (z)')
    if not rec.get('tier2'):
        raise PermissionError("step I tier 2 failed: it stops before part M for a planner's ruling, with no letter")
    return rec


# ---------------------------------------------------------------------------
# part M (phase 2)

def class_row(nm: str, pulse: str, role: Optional[str], reading: str, u: Mapping, m: Mapping, kept: bool,
              classed: bool) -> dict:
    """One setting's class under a reading beside the record's (pure): `u` and `m` the record's and the reading's
    comparisons against the reference of record ('worse', 'above', 't', 'a', 'sp', and on the resamples 'wr', 'ar',
    'wt'), each with the change from the family beside ('t_family', 'a_family')."""
    cls = class_pair(u['worse'], m['worse'], m['above'], kept) if classed else ''
    rc = classes_on_resamples(u['wr'], m['wr'], m['ar'], kept) if classed else np.array([], dtype=object)
    share = share_of(rc, cls) if classed else float('nan')
    return dict(setting=nm, pulse=pulse, role=role, classed=classed, reading=reading,
                megamat_units=reading == READING_MEGAMAT,
                change_t_uploaded=u['t'], change_all_uploaded=u['a'], spread_uploaded=u['sp'],
                change_t=m['t'], change_all=m['a'], spread=m['sp'],
                change_t_family_uploaded=u['t_family'], change_t_family=m['t_family'],
                change_all_family=m['a_family'], worse_uploaded=u['worse'], worse=m['worse'], above=m['above'],
                cls=cls, share_cls=share, firmness=firmness(share) if classed else '',
                share_worse_uploaded=float(np.mean(u['wr'])), share_worse=float(np.mean(m['wr'])),
                share_worse_uploaded_t=float(np.mean(u['wt'])), share_worse_t=float(np.mean(m['wt'])))


def comparison(a: np.ndarray, r: np.ndarray, f: np.ndarray, sp: float) -> dict:
    """A setting's comparison under one reading (pure): `a`, `r`, `f` (resamples + 1) x eight wirings of the setting,
    its reference of record and the family; the last row all the flies."""
    av = {w: a[-1, i] for i, w in enumerate(ALL_WIRINGS)}
    rv = {w: r[-1, i] for i, w in enumerate(ALL_WIRINGS)}
    fv = {w: f[-1, i] for i, w in enumerate(ALL_WIRINGS)}
    t, al = compare(av, rv, T_WIRINGS), compare(av, rv, ALL_WIRINGS)
    tf, af = compare(av, fv, T_WIRINGS), compare(av, fv, ALL_WIRINGS)
    return dict(worse=is_worse(av, rv, sp), above=is_above(av, rv), sp=sp,
                t=t['change'] if t else np.nan, a=al['change'] if al else np.nan,
                t_family=tf['change'] if tf else np.nan, a_family=af['change'] if af else np.nan,
                wr=worse_on_resamples(a[:-1], r[:-1], sp), ar=above_on_resamples(a[:-1], r[:-1]),
                wt=worse_on_resamples(a[:-1], r[:-1], sp, on_all=False))


def order_record(changes: Mapping[str, Mapping[str, float]], changes8: Mapping[str, Mapping[str, float]],
                 names: Sequence[str]) -> dict:
    """The order of the settings under the two readings (pure; the rulings, 15): per pulse, over every setting but the
    family, Spearman's rho of the mean changes over T from the family as uploaded against megamat's units, alike at
    ORDER_LEVEL or more at each pulse ('alike' needs both); the pooled rho and the eight wirings' beside."""
    u, m = changes[READING_OF_RECORD], changes[READING_MEGAMAT]
    per = {}
    for p in PULSES:
        ns = [n for n in names if CANDIDATE_BY_NAME[n].pulse == p and n != FAMILY_AT[p]]
        rho, ok = order_alike({n: u[n] for n in ns}, {n: m[n] for n in ns})
        rho8, ok8 = order_alike({n: changes8[READING_OF_RECORD][n] for n in ns},
                                {n: changes8[READING_MEGAMAT][n] for n in ns})
        per[p] = dict(rho=rho, alike=ok, n=len(ns), rho_eight=rho8, alike_eight=ok8)
    ns = [n for n in names if n not in FAMILY_AT.values()]
    pooled = order_alike({n: u[n] for n in ns}, {n: m[n] for n in ns})
    return dict(alike=bool(all(v['alike'] for v in per.values())), per_pulse=per, level=ORDER_LEVEL,
                pooled=dict(rho=pooled[0], alike=pooled[1], n=len(ns)))


def part_m(log=print) -> pd.DataFrame:
    """Part M (under the final lock, after step I's tiers 1 and 2): per setting, wiring and reading the error, its
    change from its reference of record and from the family, the spread per reading and pulse (the family's); per
    classed setting and reading beside the record, the class (`class_pair` against the reference of record; not for a
    setting tier 3 left unclassed) and its share and firmness over the resamples; the order of the settings per pulse;
    the every-view error under GUARD_READINGS beside. part_m.csv (long, per wiring), part_m_classes.csv,
    part_m_order.json, part_m_guard.csv."""
    t0 = time.time()
    lock = require_lock(final=True)
    si = require_step_i()
    draws, order = cmix_draws()
    names = list(lock['settings'])
    detail = {d['name']: d for d in lock['settings_detail']}
    not_classed = set(si.get('not_classed') or [])
    rows, crows, grows = [], [], []
    rs_all: Dict[str, Dict[str, np.ndarray]] = {}
    guard: Dict[str, Dict[str, Dict[str, float]]] = {}
    with e136() as F:
        runs_of = {}
        for nm in names:
            s = CANDIDATE_BY_NAME[nm]
            runs_of[nm] = load_runs(s, F)
            check_runs(lock, s, runs_of[nm])
    for reading in READINGS:
        ref = reading_ref(reading)
        pops = {nm: reading_pops(runs_of[nm], reading) for nm in names}
        rs_all[reading] = resampled_errors(ref, pops, draws, order)
        if reading in GUARD_READINGS:
            gref = reading_ref(reading, views=None)
            guard[reading] = {nm: errors_of(pops[nm], gref, every_view=True) for nm in names}
        log(f'part M: {reading} read ({time.time() - t0:.0f} s)')
    spreads = {(r, p): spread_of({w: rs_all[r][FAMILY_AT[p]][-1, i] for i, w in enumerate(ALL_WIRINGS)})
               for r in READINGS for p in PULSES}
    for reading in READINGS:
        for nm in names:
            s = CANDIDATE_BY_NAME[nm]
            a, r = rs_all[reading][nm], rs_all[reading][detail[nm]['reference_name']]
            f = rs_all[reading][FAMILY_AT[s.pulse]]
            for i, w in enumerate(ALL_WIRINGS):
                rows.append(dict(setting=nm, pulse=s.pulse, reading=reading, units=READING_UNITS[reading], wiring=w,
                                 in_t=w in T_WIRINGS, reference=detail[nm]['reference_name'], error=float(a[-1, i]),
                                 reference_error=float(r[-1, i]), family_error=float(f[-1, i]),
                                 change=float(a[-1, i] - r[-1, i]), change_family=float(a[-1, i] - f[-1, i]),
                                 spread=spreads[(reading, s.pulse)]))
    write_csv(pd.DataFrame(rows), 'part_m.csv')
    ch_t: Dict[str, Dict[str, float]] = {}
    ch_8: Dict[str, Dict[str, float]] = {}
    for nm in names:
        s = CANDIDATE_BY_NAME[nm]
        d = detail[nm]
        kept = d.get('role') == KEPT
        classed = bool(d.get('classed')) and nm not in not_classed
        val = {}
        for reading in READINGS:
            a = rs_all[reading][nm]
            r = rs_all[reading][d['reference_name']]
            f = rs_all[reading][FAMILY_AT[s.pulse]]
            val[reading] = comparison(a, r, f, spreads[(reading, s.pulse)])
            ch_t.setdefault(reading, {})[nm] = val[reading]['t_family']
            ch_8.setdefault(reading, {})[nm] = val[reading]['a_family']
        for reading in READINGS[1:]:
            crows.append(dict(class_row(nm, s.pulse, d.get('role'), reading, val[READING_OF_RECORD], val[reading],
                                        kept, classed), reference=d['reference_name'],
                              unclassed_by_tier3=nm in not_classed))
    cl = pd.DataFrame(crows)
    write_csv(cl, 'part_m_classes.csv')
    for reading, g in guard.items():
        for p in PULSES:
            gsp = spread_of(g[FAMILY_AT[p]])
            for nm in names:
                if CANDIDATE_BY_NAME[nm].pulse != p:
                    continue
                rv = g[detail[nm]['reference_name']]
                t, al = compare(g[nm], rv, T_WIRINGS), compare(g[nm], rv, ALL_WIRINGS)
                grows.append(dict(setting=nm, pulse=p, reading=reading, reference=detail[nm]['reference_name'],
                                  change_t=t['change'] if t else np.nan, change_all=al['change'] if al else np.nan,
                                  spread=gsp, worse=is_worse(g[nm], rv, gsp),
                                  **{f'error_{w}': g[nm][w] for w in ALL_WIRINGS}))
    write_csv(pd.DataFrame(grows), 'part_m_guard.csv')
    _write_json(results_dir() / 'part_m_order.json', dict(
        order_record(ch_t, ch_8, names), spreads={f'{r}/{p}': v for (r, p), v in spreads.items()},
        lock_sha256=lock['sha256'], time=_now()))
    provenance('m', lock, t0)
    return cl


# ---------------------------------------------------------------------------
# part E (phase 2): the leads

def entry_costs(arm_views: Mapping[str, Mapping[str, pd.Series]], ref_views: Mapping[str, Mapping[str, pd.Series]],
                ref, wirings: Sequence[str] = T_WIRINGS) -> pd.DataFrame:
    """Per stimulus, the change from the reference of record on `wirings` (mean) with that stimulus's two strength
    entries put at the reference's values on the same wiring (E197's `entry_stage_errors` with the reference's view as
    the perfect one, the flies' mean as the reference; the rulings, 17), and its fall from the change as read (a lead,
    rule 4)."""
    from experiments import E197_gate_room as G
    from kcq import population_fit as P
    qs = [q for q in P.STRENGTH_PARTS if q in ref.parts]
    entries = list(ref.mean[qs[0]].index)
    means = {q: ref.mean[q].reindex(entries).to_numpy(dtype=float)[None, :] for q in qs}
    units = {q: float(ref.one_fly[q]) for q in qs}
    base, per = [], []
    for w in wirings:
        model = {q: arm_views[w][q].reindex(entries).to_numpy(dtype=float)[None, :] for q in qs}
        perf = {q: ref_views[w][q].reindex(entries).to_numpy(dtype=float)[None, :] for q in qs}
        ref_err = G.strength_errors(perf, means, units)[0, 0]
        arm_err = G.strength_errors(model, means, units)[0, 0]
        e = G.entry_stage_errors(model, means, perf, units)[0, 0, :]
        base.append(arm_err - ref_err)
        per.append(e - ref_err)
    base_m = float(np.mean(base))
    per_m = np.mean(np.asarray(per), axis=0)
    return pd.DataFrame(dict(stimulus=entries, change=base_m, change_at_family=per_m, fall=base_m - per_m))


def subpanel_errors(s: Setting, runs: Mapping[str, object], reading: str, odors: Sequence[str]) -> Dict[str, float]:
    """A setting's strength error per wiring on a sub-panel (`odors`: the five components or the three dilutions), its
    own reference and one-fly units under the reading."""
    return errors_of(reading_pops(runs, reading), reading_ref(reading, odors))


def rise_rows(s: Setting, runs: Mapping[str, object], reading: str) -> List[dict]:
    """Per wiring the model's rise and the mixtures over the components under a reading (E137's `_rise` on the
    reading's model populations)."""
    out = []
    for w, p in reading_pops(runs, reading).items():
        out.append(dict(setting=s.name, reading=reading, wiring=w,
                        **_E137()._rise(p.values, p.responds.astype(float), CMIX)))
    return out


def flies_allowance() -> dict:
    """The flies' range of the rise and E168's highest allowance at the control mixtures (E168's `with_allowance`,
    `flies_range` under its fly reading of record)."""
    from experiments import E168_mixture_dilution_rise as E168m
    fl = E168m.with_allowance(E168m.fly_rises())
    return E168m.flies_range(fl, CMIX)


def part_e(log=print) -> dict:
    """Part E, leads only (under the final lock, after step I and part M): per classed setting worse as uploaded or in
    megamat's units against its reference of record, each stimulus's entries at the reference's values
    (part_e_entries.csv); the strength error on the components alone and the dilutions alone (part_e_subpanels.csv);
    the rise and the mixtures over the components beside the flies' range and E168's allowance (part_e_rise.csv,
    part_e.json)."""
    from kcq import population_fit as P
    t0 = time.time()
    lock = require_lock(final=True)
    require_step_i()
    detail = {d['name']: d for d in lock['settings_detail']}
    cl = pd.read_csv(results_dir() / 'part_m_classes.csv')
    x = cl[(cl['reading'] == READING_MEGAMAT) & cl['classed'].astype(bool)]
    want = set(x[x['worse_uploaded'].astype(bool) | x['worse'].astype(bool)]['setting']) | {DEPLETION_003}
    want |= {detail[n]['reference_name'] for n in want} | set(FAMILY_AT.values())
    names = [n for n in lock['settings'] if n in want]
    erows, srows, rrows = [], [], []
    with e136() as F:
        runs_of = {n: load_runs(CANDIDATE_BY_NAME[n], F) for n in names}
    for reading in (READING_OF_RECORD, READING_MEGAMAT):
        ref = reading_ref(reading)
        views = {n: {w: P.reference_views(p, ref) for w, p in reading_pops(runs_of[n], reading).items()}
                 for n in names}
        for n in names:
            if not detail[n].get('classed'):
                continue
            ec = entry_costs(views[n], views[detail[n]['reference_name']], ref)
            erows += [dict(setting=n, reading=reading, reference=detail[n]['reference_name'], **r)
                      for r in ec.to_dict(orient='records')]
        for n in names:
            s = CANDIDATE_BY_NAME[n]
            for lab, od in (('components', CMIX_COMPONENTS), ('dilutions', CMIX_DILUTIONS)):
                e = subpanel_errors(s, runs_of[n], reading, od)
                srows += [dict(setting=n, reading=reading, subpanel=lab, wiring=w, error=v) for w, v in e.items()]
            rrows += rise_rows(s, runs_of[n], reading)
        log(f'part E: {reading} ({time.time() - t0:.0f} s)')
    write_csv(pd.DataFrame(erows), 'part_e_entries.csv')
    write_csv(pd.DataFrame(srows), 'part_e_subpanels.csv')
    write_csv(pd.DataFrame(rrows), 'part_e_rise.csv')
    al = flies_allowance()
    rec = dict(leads='rule 4: leads, never results', allowance=al, settings=names, lock_sha256=lock['sha256'],
               time=_now())
    _write_json(results_dir() / 'part_e.json', rec)
    provenance('e', lock, t0)
    return rec


# ---------------------------------------------------------------------------
# the score (phase 2)

def other_panels_rows() -> Optional[pd.DataFrame]:
    """Parts A and V's rows (part_a.csv, part_v.csv) where written, else None."""
    fs = [results_dir() / f for f in ('part_a.csv', 'part_v.csv') if (results_dir() / f).exists()]
    return pd.concat([pd.read_csv(f) for f in fs], ignore_index=True) if fs else None


def _panel_worse(g: pd.DataFrame) -> bool:
    a = {str(r.wiring): float(r.error) for r in g.itertuples()}
    f = {str(r.wiring): float(r.family_error) for r in g.itertuples()}
    return is_worse(a, f, float(g['spread'].iloc[0]))


def other_panel_detail(rows: Optional[pd.DataFrame]) -> Dict[str, dict]:
    """Per setting (pure): part A's (panel, condition) groups worse of record and whether each is worse on the matched
    odors; part V's sets read, whether the setting is worse of record on validation2 and whether each set is worse."""
    out: Dict[str, dict] = {}
    if rows is None or not len(rows):
        return out
    for nm, x in rows.groupby('setting'):
        d = dict(a={}, v={}, v_worse_of_record=None)
        for (part, panel, cond), g in x.groupby(['part', 'panel', 'condition']):
            if part == 'A':
                d['a'][f'{panel}/{cond}'] = dict(of_record_worse=bool(g['of_record_worse'].iloc[0]),
                                                 worse=_panel_worse(g))
            elif part == 'V':
                d['v'][str(panel)] = _panel_worse(g)
                d['v_worse_of_record'] = bool(g['of_record_worse'].iloc[0])
        out[str(nm)] = d
    return out


def other_panel_letters(rows: Optional[pd.DataFrame]) -> Dict[str, Optional[bool]]:
    """(f) and (g) from parts A and V's rows (pure; None where not read; the rulings, (g)). (f): a setting worse of
    record on the APL16 somata (APL on or off) and not worse on the 13 matched odors. (g): a setting worse of record on
    validation2 with both sets read and worse on neither; one set worse is a near-tie, listed ('g_near_ties'); a
    dropped set gives that setting no say. Leads on all the flies, with no share."""
    if rows is None or not len(rows):
        return dict(f=None, g=None, g_near_ties=[])
    det = other_panel_detail(rows)
    f_hit, f_read, g_hit, g_read, g_near = False, False, False, False, []
    for nm, d in det.items():
        for k, v in d['a'].items():
            f_read = True
            if v['of_record_worse'] and not v['worse']:
                f_hit = True
        if d['v']:
            g_read = True
            if d['v_worse_of_record'] and len(d['v']) == 2:
                n_worse = sum(bool(x) for x in d['v'].values())
                if n_worse == 0:
                    g_hit = True
                elif n_worse == 1:
                    g_near.append(nm)
    return dict(f=f_hit if f_read else None, g=g_hit if g_read else None, g_near_ties=sorted(g_near))


def keeps_every_panel(other: Optional[pd.DataFrame], guard: Optional[pd.DataFrame],
                      name: str = DEPLETION_003) -> dict:
    """"With (b)" (pure; the rulings): the panels the depletion at 0.03 is worse on, among the 13 matched odors with
    APL on and off, sets i and j, and the every-view error in megamat's units; 'keeps' where none (None where a panel
    is not read)."""
    worse, unread = [], []
    det = other_panel_detail(other).get(name) if other is not None else None
    if not det:
        unread += ['the APL16 somata on the 13 matched odors', 'validation2 sets i and j']
    else:
        worse += [f'APL16 {k} (13 matched odors)' for k, v in det['a'].items() if v['worse']]
        if len(det['a']) < 2:
            unread.append('the APL16 somata on the 13 matched odors (APL on and off)')
        worse += [k for k, v in det['v'].items() if v]
        if len(det['v']) < 2:
            unread.append('validation2 sets i and j')
    g = guard[(guard['setting'] == name) & (guard['reading'] == READING_MEGAMAT)] if guard is not None else None
    if g is None or not len(g):
        unread.append("the every-view error in megamat's units")
    elif bool(g['worse'].iloc[0]):
        worse.append("the every-view error in megamat's units")
    return dict(keeps=None if unread else not worse, worse_on=worse, not_read=unread)


def h_direction(cls: str, role: Optional[str]) -> str:
    """The direction of a class (h) counts (pure; the rulings, 20): a hold that turns pays in megamat's units (worse
    there, not as uploaded); a paying setting that turns is worse as uploaded and not above in megamat's units."""
    if cls == PAYS_MEGAMAT_ONLY or (cls == TURNS and role == KEPT):
        return "worse in megamat's units, not as uploaded" + (' (a hold of record)' if role == KEPT else '')
    return "worse as uploaded, not above in megamat's units"


def outcome_letters(identity: Optional[Mapping], m: Optional[pd.DataFrame], order: Optional[Mapping],
                    e: Optional[pd.DataFrame] = None, other: Optional[Mapping] = None,
                    with_b: Optional[Mapping] = None) -> dict:
    """The letters under the rulings (pure): the first of (z), (a), (b), (c) that applies; (d) to (h) beside. `identity`
    step I's record (tier 1 failing gives (z); tier 2 failing gives no letter, 'stopped'); `m` part M's classes,
    `order` part M's order record, `e` part E's entries, `other` (f) and (g), `with_b` `keeps_every_panel`'s."""
    identity = identity or {}
    if not identity.get('tier1'):
        return dict(first='z', beside={})
    if not identity.get('tier2'):
        return dict(first=None, beside={}, stopped="step I's tier 2: a planner's ruling first")
    x = m[(m['reading'] == READING_MEGAMAT)] if m is not None else pd.DataFrame(columns=['classed', 'setting', 'cls'])
    classed = x[x['classed'].astype(bool)]
    not_classed = list(identity.get('not_classed') or [])
    alike = bool((order or {}).get('alike'))
    all_return = bool(len(classed)) and bool(classed['cls'].isin(list(A_CLASSES)).all())
    d3 = classed[classed['setting'] == DEPLETION_003]
    turned = bool(len(d3)) and str(d3['cls'].iloc[0]) == TURNS
    b_firm = firmness(float(d3['share_cls'].iloc[0])) if turned else None
    if all_return and alike and not not_classed:
        first = 'a'
    elif turned:
        first = 'b'
    else:
        first = 'c'
    beside: Dict[str, Optional[bool]] = {}
    if e is not None and len(e) and len(d3):
        y = e[(e['setting'] == DEPLETION_003) & (e['reading'] == READING_OF_RECORD)]
        sp = float(d3['spread_uploaded'].iloc[0])
        beside['d'] = bool(len(y)) and bool((y['change_at_family'] <= sp).any())
    else:
        beside['d'] = None
    beside['e'] = bool(len(classed[classed['setting'].isin(OUTCOME_E_SETTINGS) & (classed['cls'] == TURNS)]))
    other = other or {}
    beside['f'] = other.get('f')
    beside['g'] = other.get('g')
    h_set = classed[~classed['setting'].isin((DEPLETION_003,) + OUTCOME_E_SETTINGS)]
    h = h_set[h_set['cls'].isin([TURNS, PAYS_MEGAMAT_ONLY])]
    beside['h'] = bool(len(h))
    near = classed[classed['cls'] == NEAR_TIE]['setting'].tolist()
    out = dict(first=first, beside=beside, near_ties=near, g_near_ties=list(other.get('g_near_ties') or []),
               alike=alike, all_return=all_return, not_classed=not_classed,
               turns=classed[classed['cls'] == TURNS]['setting'].tolist(),
               pays_megamat_only=classed[classed['cls'] == PAYS_MEGAMAT_ONLY]['setting'].tolist(),
               h_settings=[dict(setting=r.setting, cls=r.cls, role=getattr(r, 'role', None),
                                direction=h_direction(r.cls, getattr(r, 'role', None))) for r in h.itertuples()])
    if first == 'b':
        out['b_firmness'] = b_firm
        out['b_near_tie'] = b_firm != FIRM
        out['with_b'] = dict(with_b or {}, words=WITH_B)
    return out


def part_score(log=print) -> dict:
    """The score (score.json): the letters from step I, part M, part E and, where written, parts A and V."""
    t0 = time.time()
    lock = require_lock(final=True)
    si = _read_json(results_dir() / 'step_i.json')
    ok = bool(si.get('tier1')) and bool(si.get('tier2'))
    m = pd.read_csv(results_dir() / 'part_m_classes.csv') if ok else None
    order = _read_json(results_dir() / 'part_m_order.json') if ok else None
    pe = results_dir() / 'part_e_entries.csv'
    e = pd.read_csv(pe) if ok and pe.exists() else None
    rows = other_panels_rows()
    other = other_panel_letters(rows)
    pg = results_dir() / 'part_m_guard.csv'
    guard = pd.read_csv(pg) if ok and pg.exists() else None
    letters = outcome_letters(si, m, order, e, other, keeps_every_panel(rows, guard))
    rec = dict(letters=letters, outcomes=OUTCOMES, lock_sha256=lock['sha256'], step_i=dict(
        tier1=si.get('tier1'), tier2=si.get('tier2'), not_classed=si.get('not_classed')),
               leads='(d) to (g) are leads (rule 4); (f) and (g) carry no share', time=_now(), host=_host(),
               **_commits())
    _write_json(results_dir() / 'score.json', rec)
    provenance('score', lock, t0)
    log(f"score: first ({letters['first']}), beside {letters.get('beside')}")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=['step0', 'survey', 'lock', 'stepI', 'm', 'e', 'score'])
    a = ap.parse_args(argv)
    {'step0': part_step0, 'survey': part_survey, 'lock': make_lock, 'stepI': part_step_i, 'm': part_m, 'e': part_e,
     'score': part_score}[a.part]()


if __name__ == '__main__':
    main()

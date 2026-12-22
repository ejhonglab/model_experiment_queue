#!/usr/bin/env python3
"""E202, the fit of megamat's stages made at the flies' pulses, with a depletion at the PN boutons free, read at both
pulses (experiment_priorities.md E202; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31;
moved in by hal 2026-12-21 19:50 under the idle-host rule; claimed by disco 2026-12-21 19:52; the planner's full text in
the shared directory's notes/E200_to_E202_entries_planner.md). Megamat's fit of the antennal lobe's two terms and the
calyx's two scales made again at Remy's 3 s pulse, with the depletion's release probability as a fifth factor, on the
hemibrain's wiring and one re-draw (real and M1); its point then on the other wirings, the held-out panels and the
half-second pulse. No panel in the loss, no input factor, no olfsysm change. Only Pratyush's hemibrain (the family's
eight wirings, 'first' claws pinned).

The design (the entry's; the lock, experiments/E202_lock.json, fixes every definition before any read):
- the runner and the hold: E175's (`simulate_read`: E136's `hold_at` of A1 at the point's four coordinates with the
  depletion's kwargs and the pulse's timing passed through, both response rates held again at the pulse, megamat's at
  the flies' 0.0915 by E136's `read_targets`; built again and run with every window and the spike times; saved by
  E175's `save_read`), each read as E181's `read` makes one;
- the fit: E136's search (`search`: E136's `fit_arm` Nelder-Mead on log factors with its memo, XATOL / FATOL, its bound
  penalty, one restart from the best point at half the steps when RESTART_MIN_LEFT or more calls are left) over five
  factors: the PN normalization's two terms (E136's 'inhadd', 'inhsc'), APL->bouton ('aplpn'), KC-KC ('kckc'), and the
  depletion's release probability ('dep', the log factor on 0.01; 0.003 to 0.05; recovery 1 s), E136's bounds for the
  four; from the fitted model's point (E181's lock's 'fitted', E175's) with the depletion at 0.01 (E177's setting); the
  loss megamat's stage error at 3 s against half a over real and M1 (E136's StageLoss 'stage_error': the two wirings'
  mean views, as E136's loss) plus E136's hold penalty; 80 calls at most (MAX_CALLS);
- the fit by claims (`part_fit`): each new point of the search is one call of two reads (real and M1), its coordinates
  written to points/<point>.json and its two rows listed before any lane reads them; lanes (and the driver itself, with
  --lane) claim and read them; the driver waits for both rows, scores the call from the saved runs and records it in
  calls_<run>.json. A restarted driver replays the recorded calls in order without reading them again (the search is
  deterministic given the recorded losses); a recorded call that the search does not propose again at its place stops
  it with an error;
- "falls": megamat's stage error on T against half b lies under the fitted model's at the flies' pulses (1.009) by more
  than BAR (0.063); between 0.063 and E198's bar at 3 s (0.0742) it is a near-tie;
- "holds": E139's class as E181 read it at the flies' pulses (E181's `gated_class`, E177's `e139_class` against the
  family with E181's spreads and bar): no megamat stage and no held-out panel worse than the family's beyond its own
  spread;
- the budget: 230 reads; 400 with the twin.

Steps (the read list's waves; WAVES):
- 0, no simulation (`part_step0`): whether "megamat only" stands firmly at the three settings at 3141 (E181's
  depletions at 0.01 and 0.03 and E198's accommodation): E201's shares once its score is out. Stop rule (`step0_rule`):
  the fit is made only if at least one keeps "megamat only" on fewer than 0.8 of the resamples; it is not made if E200
  has reported its outcome (b) before the first call (checked again by the driver before it lists its first call);
- I (wave 'I', 2 reads): the identities at 3 s on the hemibrain's wiring: E175's fitted model and E181's calyx at 3141
  with the depletion at 0.03, each through this path against its saved run (E178's `compare_run`, E181's `hold_rows`):
  0 differing counts and responses (a failure stops everything: (z)); a stage matrix, a hold or spike times that differ
  stop the lanes as an error of the path;
- 1 (wave 'F', 160 reads at most): the fit at 3 s;
- 2 (wave 'P', 8 reads): its point (the best call) on T, megamat at 3 s and at 0.5 s, against both halves. Stop rule:
  with no fall at 3 s the entry ends at (c) and no panel is read;
- 3 (wave 'G', 26 reads, on a fall): megamat on P1 and P2, validation2 and the mixtures at 3 s and the APL16 input at
  2 s on all eight wirings (E181's step-2 path), with the four realism bands;
- 3h (wave 'H', 24 reads, only on a hold): validation2, the mixtures and the APL16 input at 0.5 s on all eight;
- the twin (waves 'W' and 'X', 168 reads, only on a fall): the same fit at the half-second pulse from the same start,
  with its point on T at both pulses; a fall is named the pulse's only beyond the twin's by the bar.

Outcomes (`outcome_letters`): the first of (z), (a), (b), (c) that applies; (d) and (e) beside.

Lock amendment a1 (planned by a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-21 20:23; the record in
the shared directory's notes/E202_step0_ruling_planner.md, part 2; AMENDMENT_A1): step 0's verdict on E201's score is
(z) under amendment a1, the locked verdict ("as locked, step 0 opens the fit") kept beside it in step0.json; a1's
values are read again from E201's files, and where one differs by more than 0.0005 step 0 waits for planning
(`step0_verdict`). Written by --part amend-a1, every earlier byte of the lock kept.

Parts (CLI `--part`):
- lock: the lock to experiments/E202_lock.json and results/.../lock.json, the same bytes (commit it before any read);
- amend-a1: amendment a1 appended to both copies of the lock (commit it before step 0's record);
- copy-lock: the committed lock copied to results/.../lock.json;
- step0 [--fallback] (no simulation, under the committed lock): step0.json and step0_shares.csv (--fallback: E201's
  reader run in step0_e201/ first, while E201's own score is not out);
- identity [--which e175 e181]: step I for the code as it stands (identity_<digest[:12]>.csv and .json; the digest is
  of the read path's files and olfsysm's source_sha256, so one host's record serves every host at the same code);
- fit [--lane L] [--twin] [--reverse]: the fit's driver (with --lane it also reads its calls' rows as a lane);
- read --lane L [--reverse] [--max-rss-gb G] [--waves ...] [--pulses ...] [--wait]: a lane by claims (--wait: while
  a driver is running, wait for its calls instead of ending; --pulses 0.5: only the half-second rows, hal's lanes);
- release [--wave P|G|H|X]: the score made, then the gated waves whose gate it opens listed;
- list: the listed reads with their state;
- score (no simulation): score.json, score_calls_<run>.csv, score_megamat.csv, score_panels.csv, score_apl16.csv;
- variants: variants.csv for the model-output archive's params.csv.

Outputs: <shared>/results/E202_pulse_stage_fit/ (lock.json, step0*, identity_*, points/, calls_fit.json,
calls_twin.json, state_<run>.json, read_list.csv, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/,
score*, variants.csv); runs in outputs/E202_pulse_stage_fit/read/ (of the checkout the lane runs from) and the
archive's data/model_outputs/E202_pulse_stage_fit/read/ (E175's layout), where every host's driver finds them.

Concentrations: megamat at 10^-3 on both sides; validation2 and the mixtures as their reads of record. Every APL16 read
involves paa, euc and -aPine, whose model input is the ORN data within 1 log10 unit of the flies' concentrations
(H.APPROX_CONC_NOTE); megamat's, validation2's and the mixtures' do not.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part lock     # then commit experiments/E202_lock.json
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part step0
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part identity
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part fit --lane <host>-<n> [--max-rss-gb 16]
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part read --lane <host>-<n> --wait --reverse
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part read --lane hal-<n> --pulses 0.5   # hal
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part release
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part score
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import re
import sys
import time
import traceback
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as E181
from experiments import E190_glomerulus_apl_site_fits as M
from kcq import harness as H

EXPERIMENT = 'E202_pulse_stage_fit'
SCRIPT = 'experiments/E202_pulse_stage_fit.py'
LOCK_COPY = H.HERE / 'experiments' / 'E202_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E202'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
CANONICAL_NAME = "the fit of megamat's stages made at the flies' pulses"
SPEC_NOTE = 'notes/E200_to_E202_entries_planner.md'
PRIORITIES = 'experiment_priorities.md'
ENTRY = ("experiment_priorities.md item E202 (planned by " + PLANNER + "; moved in by hal 2026-12-21 19:50 as fifth, "
         "under the idle-host rule with Tom's word of 2026-12-21 about 10:33 in hal's terminal behind it; claimed by "
         "disco 2026-12-21 19:52; the planner's text in " + SPEC_NOTE + ")")
EXIT_RESTART = P.EXIT_RESTART
DEFAULT_MAX_RSS_GB = 16.0
# the driver's and the waiting lanes' poll (s), and the age of a driver's heartbeat after which a waiting lane ends
POLL_S = 60.0
STALE_MIN = 180.0

E175_RESULTS = 'E175_flies_pulse_stages'
E181_RESULTS = 'E181_bound_and_depletion_terms'
E198_RESULTS = 'E198_pulse_bar_panels'
E200_RESULTS = 'E200_diagnostic_odors_pn_stage'
E201_RESULTS = 'E201_pulse_falls_fly_sampling'

PANEL = 'megamat'
APL16 = 'apl16'
FIT_WIRINGS: Tuple[str, ...] = ('real', 'M1')         # the hemibrain's wiring and one re-draw (S, as E136's fit)
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
ALL_WIRINGS: Tuple[str, ...] = T_WIRINGS + S_WIRINGS  # E181's step-2 order: per panel T before S
OTHER_S: Tuple[str, ...] = ('P1', 'P2')               # "megamat on the two other wirings"
HELD_OUT_PANELS: Tuple[str, ...] = ('validation2', 'mixtures')
HALF_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', APL16)   # E181's HALF_PANELS
FLIES_PULSE = float(P.PULSES[PANEL])                  # 3 s
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'
FIT_HALF = 'fit'                                      # E136's half a
HELD_HALF = 'held'                                    # E136's half b

# ---------------------------------------------------------------------------
# the five factors (log factors; E136's A1 in E135's 'search' mode, and the depletion's)

E136_COORDS: Tuple[str, ...] = ('aplpn', 'kckc', 'inhadd', 'inhsc')
COORDS: Tuple[str, ...] = E136_COORDS + ('dep',)
DEP_START = 0.01                                      # E177's setting: bouton_ves_p at the start
DEP_TAU = 1.0                                         # bouton_tau_r, fixed (recovery over 1 s)
DEP_RANGE: Tuple[float, float] = (0.003, 0.05)        # the entry's bounds of the release probability
DEP_BOUNDS: Tuple[float, float] = (float(np.log(DEP_RANGE[0] / DEP_START)), float(np.log(DEP_RANGE[1] / DEP_START)))
DEP_FIRST_STEP = float(np.log(3.0))                   # 0.01 -> 0.03 (E177's and E181's dep0.03); OPEN_POINTS
MAX_CALLS = 80
FIT_RUNS: Dict[str, dict] = {
    'fit': dict(prefix='fitp', pulse=None, wave='F', point='fitpt',
                words="the fit at megamat's 3 s pulse"),
    'twin': dict(prefix='twinp', pulse=HALF_PULSE, wave='W', point='twinpt',
                 words='the twin: the same fit at the half-second pulse'),
}

# ---------------------------------------------------------------------------
# the bars and the record

BAR = 0.063                                           # Tom, 2026-12-20 10:40: megamat's bar
BAR_3S_QUOTED = 0.074                                 # E198's bar read at 3 s, as the entry quotes it
FITTED_QUOTED = 1.009                                 # the fitted model on T against half b at the flies' pulses
FITTED_HALF_QUOTED = 0.934                            # the same at the half-second pulse (E136's A1)
FLIES_QUOTED = 0.856                                  # the flies (E136's yardstick) at the flies' pulses
QUOTED_TOL = 0.001
FIRM_SHARE = 0.8                                      # "stands firmly": E143's and E182's CLASS_SHARE
# step 0's stop rule, word for word as the entry gives it
STOP_RULE_ENTRY = ('Stop rule: the fit is made only if at least one of the three keeps "megamat only" on fewer than 0.8 '
                   'of the resamples. It is also not made if E200 has reported its outcome (b) before the first call. '
                   'Either way the entry then ends with a one-page note.')
MEGAMAT_ONLY = 'megamat only'
STEP0_SETTINGS: Dict[str, str] = {                    # the three settings at 3141 whose "megamat only" step 0 reads
    'dep0.01': 'BK-a3141-g1-dep0.01', 'dep0.03': 'BK-a3141-g1-dep0.03', 'accom': 'BK-a3141-g1-a500t'}
STEP0_BAR = 0.030                                     # the classes as scored: E181's bar of record at the flies' pulses

# ---------------------------------------------------------------------------
# lock amendment a1 (planned by a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-21 20:23; applied by
# disco 2026-12-21 20:37): step 0's verdict on E201's score, (z), with the locked verdict beside. The record is part 2
# of the saved note, word for word, with its three placeholders filled as A1_FILLS gives them.

A1_NOTE = 'notes/E202_step0_ruling_planner.md'
A1_NOTE_SHA256 = '1332fcb768f947b0fa1674c7c392d80efde649b6678764c6a29c099b5172fc1e'
A1_FILLS: Tuple[Tuple[str, str], ...] = (
    ('"applied": "by disco 2026-12-21 <TIME>, as returned"',
     '"applied": "by disco 2026-12-21 20:37, as returned"'),
    ('"sha256": "<sha256 of the saved text>"',
     '"sha256": "1332fcb768f947b0fa1674c7c392d80efde649b6678764c6a29c099b5172fc1e"'),
    ('"the ruling": "planner spawned 2026-12-21 20:23; returned <TIME>; its form as an amendment <TIME>"',
     '"the ruling": "planner spawned 2026-12-21 20:23; returned 20:32; its form as an amendment 20:37"'))
A1_RECORD_TEXT = r'''"amendment_a1": {
 "id": "a1",
 "provenance": "(planned by a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-21 20:23)",
 "applied": "by disco 2026-12-21 20:37, as returned",
 "note": {
  "path": "notes/E202_step0_ruling_planner.md",
  "sha256": "1332fcb768f947b0fa1674c7c392d80efde649b6678764c6a29c099b5172fc1e"
 },
 "amends": "step 0's verdict on E201's score, and nothing else: step0.settings, step0.firm, step0.bar, step0.rule and step0.rule_as_coded stand as locked, with every other entry of the lock",
 "in_view": "the data step 0's rule reads: E201's class shares, panel costs and what each class turns on for the three settings at 3141 (files under 'source'), E201's note and atlas's post of 2026-12-21 20:21; no step0.json, identity, call or read of E202 existed, and no model was run",
 "written": "after E201's shares were read, before any record or read of E202",
 "sequence": {
  "the entry's stop rule": "2026-12-21 19:50 (moved in by hal)",
  "E201 scored": "2026-12-21 20:16 on atlas, posted 20:21",
  "this lock's coded reading": "b4ad8a0, 2026-12-21 20:25:00",
  "this lock": "01e0729, 2026-12-21 20:25:16, sha256 c4180ae7a80671228d0ff6a58e28c5869f6b012bb4fdb86e4dd651304cc55a8d",
  "the ruling": "planner spawned 2026-12-21 20:23; returned 20:32; its form as an amendment 20:37"
 },
 "source": {
  "e201 lock_sha256": "bbf576a1b1e99113b65a69f8e167d5484b9a104e08dbeb7128a27ee132860d05",
  "e201 class_shares.csv": "e586bf4df8809d3b8d35ca20704ec8b46dd26ae05ab541a571e60fa5bd5be62f",
  "e201 panel_costs.csv": "f853f6b0b8a55028d8d9582b534d4416d00ee09a2bac64372d567c7ef39233b0",
  "e201 turns_on.csv": "e28d9fa2b0f0d38e5906e69f39097c2c9b698588ad33b17f5d94078c4b9aab20"
 },
 "values": {
  "kind": "e139@0.030",
  "megamat_only": {"dep0.01": 0.563, "dep0.03": 0.794, "accom": 0.483},
  "holds": {"dep0.01": 0.0, "dep0.03": 0.05, "accom": 0.0},
  "megamat_only_or_worse": {"dep0.01": 1.0, "dep0.03": 0.95, "accom": 1.0},
  "control_mixtures_worse": {"dep0.01": 0.945, "dep0.03": 0.872, "accom": 1.0},
  "control_mixtures_worse_words": "panel_costs.csv: panel mixtures/cmix/on, view strength, against family, share_worse (worse than the family's beyond the spread of 0.027)",
  "tolerance": 0.0005
 },
 "verdict_as_locked": {
  "open": true,
  "letter": null,
  "words": "step0_rule on E201's shares: every share is under 0.8 and E200 has not reported (b), so the fit is made"
 },
 "verdict": {
  "open": false,
  "letter": "z",
  "words": "step 0 stops the fit: the three settings at 3141 leave a megamat fit no room to fall and hold"
 },
 "ruling": "The stop rule tests whether the case against the fit stands through the flies' sampling: that every fall beyond megamat's bar at the flies' pulses pays at held-out panels, which a megamat fit cannot see (the entry's Why; the planner: 'the fit starts only if its step 0 leaves room'). A share of 'megamat only' under 0.8 was written as the sign that this case does not stand. On E201's score the share is under 0.8 at all three settings because the other resamples give a worse class, in which megamat's KC somata pay too; 'holds' returns on 0, 0.05 and 0, and the control mixtures stay worse than the family's beyond their spread on 0.945, 0.872 and 1.000. So the case stands, step 0 leaves no room, and the fit is not made: outcome (z) under amendment a1.",
 "reason": "the rule's condition is met for the opposite of the reason it was written for; megamat's somata are in the fit's loss and no panel is, so the fit's likeliest end is 'megamat only', which fixed values already give; the ruling planner's estimate of a fall that holds is about 1 in 40, for about 8 h of code and 25 to 51 lane-hours",
 "no_new_rule": "no threshold is added, and no share other than the lock's is given one; a1 is a verdict on E201's score as read under 'values', not a rule for other data",
 "if_values_differ": "step 0 reads 'values' again from E201's files; where one differs by more than the tolerance, a1's verdict is not applied, 'open' is null and step 0 waits for planning",
 "e200": "not read by a1; where the locked rule itself closes step 0 (E200 has reported (b)), that verdict is the lock's own and a1's stands beside it",
 "marking": "every letter is written '(z) under amendment a1', with 'as locked, step 0 opens the fit' beside; the close is worded as a ruling on saved runs, not as a fit's result",
 "closes": "no megamat fit at 3 s follows under the idle-host rule; fits stay allowed (Tom, 2026-12-07 11:03), and no model was fitted for the flies' pulses"
}'''
AMENDMENT_A1: Dict[str, object] = json.loads('{' + A1_RECORD_TEXT + '}')['amendment_a1']
# step 0's 'why' under a1 (the note's part 2, "What step 0's record (step0.json) should say")
A1_WHY = ("(z) under amendment a1: step 0 stops the fit. 'Megamat only' is under 0.8 at all three settings because the "
          "other resamples give a worse class ('holds' on 0, 0.05 and 0), and the control mixtures stay worse than the "
          "family's beyond their spread on 0.945, 0.872 and 1.000. As locked, step 0 opens the fit.")
# "megamat only or a worse class": the shares of the classes in which a stage or a panel pays ('megamat only', a
# megamat stage, another view; PAYS_CLASSES below), which with 'holds' make up every resample at the three settings
A1_WORSE_CLASSES: Tuple[str, ...] = ('megamat only', "one stage at another's cost", "strength at another view's cost")
# the control mixtures' row of E201's panel_costs.csv that a1's 'control_mixtures_worse' reads
A1_CMIX = dict(panel='mixtures/cmix/on', view='strength', against='family', column='share_worse')

# ---------------------------------------------------------------------------
# step I

IDENTITY_WIRING = 'real'
IDENTITIES: Dict[str, dict] = {
    'e175': dict(arm='fitted', base=E181.FITTED, p=None, against=E175_RESULTS, against_tag='fitted_megamat_real',
                 words="E175's fitted model on megamat at 3 s on the hemibrain's wiring, through this path (no "
                       "depletion), against E175's saved run"),
    'e181': dict(arm='BK-a3141-g1-dep0.03', base=E181.CELL_ARM, p=0.03, against=E181_RESULTS,
                 against_tag='BK-a3141-g1-dep0.03_megamat_real',
                 words="E181's calyx at 3141 with the depletion at 0.03 on megamat at 3 s on the hemibrain's wiring, "
                       "through this path, against E181's saved run (its step 2)"),
}
IDENTITY_KEYS: Tuple[str, ...] = tuple(IDENTITIES)
IDENTITY_GATE = ("0 differing spike counts and responses, APL on and off, and the saved run found (a failure is outcome "
                 "(z) and stops everything); a stage matrix beyond E175's WINDOW_TOL, a hold's parameter or factor "
                 "beyond a relative 1e-12 of the saved run's (E181's HOLD_PARAM_RTOL) or spike times that differ stop "
                 "the lanes as an error of the path, not (z) (E181's rulings, edit 2); a value within 1e-12 and not "
                 "equal is a last-bit row, named, gating nothing")

# ---------------------------------------------------------------------------
# the waves of the read list and their budgets

WAVES: Dict[str, dict] = {
    'I': dict(words="step I: the identities at 3 s on the hemibrain's wiring", budget=2),
    'F': dict(words="step 1: the fit at 3 s, a call's two reads on real and M1", budget=2 * MAX_CALLS),
    'P': dict(words="step 2: its point on T, megamat at 3 s and at 0.5 s", budget=8),
    'G': dict(words="step 3, on a fall: megamat on P1 and P2, validation2 and the mixtures at 3 s and the APL16 input "
                    "at 2 s on all eight", budget=26),
    'H': dict(words="step 3h, only on a hold: validation2, the mixtures and the APL16 input at 0.5 s on all eight",
              budget=24),
    'W': dict(words="the twin, on a fall: the same fit at 0.5 s", budget=2 * MAX_CALLS),
    'X': dict(words="the twin's point on T, megamat at 3 s and at 0.5 s", budget=8),
}
TWIN_WAVES: Tuple[str, ...] = ('W', 'X')
BUDGET = 230                                          # without the twin
BUDGET_TWIN = 400                                     # with it
LANE_WAVES: Tuple[str, ...] = ('F', 'P', 'G', 'H', 'W', 'X')
GATED_WAVES: Tuple[str, ...] = ('P', 'G', 'H', 'X')
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'arm', 'point', 'panel', 'wiring', 'pulse', 'check', 'listed',
                                 'listed_host', 'listed_commit')
LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'arm', 'point', 'panel', 'wiring', 'pulse', 'check')

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests

fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb


# ---------------------------------------------------------------------------
# folders

def out_dir() -> Path:
    """<shared>/results/E202_pulse_stage_fit/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E202_pulse_stage_fit/[part] (created; H.outputs_dir, the checkout the lane runs from)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then the archive's read/ (shared: a driver on
    one host scores the runs a lane on another saved)."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _results(name: str) -> Path:
    """Another experiment's results folder (DIRS 'results_<name>' in tests)."""
    return Path(DIRS[f'results_{name}']) if f'results_{name}' in DIRS else H.shared_dir() / 'results' / name


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir() (E198's `_write_csv`'s form: through a temporary file, dicts and lists as JSON)."""
    from experiments import E198_pulse_bar_panels as E198
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(E198._str_keys(x))) if isinstance(x, (dict, list, tuple))
                                  else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# points, arms and tags

CALL_RE = re.compile(r'^(fitp|twinp)(\d{3})$')


def call_point(k: int, run: str = 'fit') -> str:
    """The point of call k of a run: 'fitp<k:03d>' or 'twinp<k:03d>'."""
    k = int(k)
    if not 0 <= k < MAX_CALLS:
        raise ValueError(f'call {k} is outside 0 to {MAX_CALLS - 1}')
    return f"{FIT_RUNS[run]['prefix']}{k:03d}"


def arm_of(point: str, pulse: Optional[float] = None) -> str:
    """A point's arm at a pulse: the point's name at each panel's flies' pulse, '<point>-p05' at the half-second
    pulse (no '_': tags are '<arm>_<panel>_<wiring>')."""
    if pulse is None:
        return point
    if float(pulse) != HALF_PULSE:
        raise ValueError(f'{pulse=}')
    return f'{point}-{HALF_SUFFIX}'


def call_arm(k: int, twin: bool = False) -> str:
    """The arm of call k: 'fitp<k:03d>' (the fit at 3 s) or 'twinp<k:03d>-p05' (the twin at 0.5 s)."""
    run = 'twin' if twin else 'fit'
    return arm_of(call_point(k, run), FIT_RUNS[run]['pulse'])


def point_of_arm(arm: str) -> Tuple[str, Optional[float]]:
    """(the point's name in points/, the pulse: None for each panel's flies' pulse, HALF_PULSE for '-p05')."""
    s = str(arm)
    if s.endswith(f'-{HALF_SUFFIX}'):
        return s[:-len(f'-{HALF_SUFFIX}')], HALF_PULSE
    return s, None


def read_pulse(panel: str, pulse: Optional[float]) -> float:
    """A read's pulse: the panel's flies' pulse (E175's PULSES) or the half second."""
    return float(P.PULSES[panel]) if pulse is None else float(pulse)


def tag_of(arm: str, panel: str, wiring: str) -> str:
    """E175's tag '<arm>_<panel>_<wiring>'."""
    return P.read_tag(P.ReadPt(arm, panel, wiring))


def dep_of(z: Mapping[str, float]) -> float:
    """The release probability of coordinates `z`: DEP_START x exp(z['dep'])."""
    return float(DEP_START * np.exp(float(z['dep'])))


def make_point(name: str, z: Mapping[str, float], p: Optional[float] = None, **extra) -> dict:
    """A point's record: its coordinates (COORDS; 'dep' left out for a point without the depletion), the release
    probability `p` (computed from z['dep'] once, here, unless given: step I's 'e181' gives 0.03 as written) and the
    recovery, with `extra` beside."""
    zz = {k: float(z[k]) for k in E136_COORDS}
    out = dict(name=str(name), z=zz, p=None, tau=None)
    if 'dep' in z or p is not None:
        out['z']['dep'] = float(z['dep']) if 'dep' in z else float(np.log(float(p) / DEP_START))
        out['p'] = float(p) if p is not None else dep_of(z)
        out['tau'] = DEP_TAU
    out.update(extra)
    return out


def arm_kws(point: Mapping) -> Dict[str, float]:
    """The point's kwargs passed through E175's runner: the depletion's (bouton_ves_p, bouton_tau_r) where it has one,
    none otherwise (step I's 'e175')."""
    if point.get('p') is None:
        return {}
    return dict(bouton_ves_p=float(point['p']), bouton_tau_r=float(point['tau']))


def make_arm(arm: str, point: Mapping) -> 'P.Arm':
    """E175's Arm of a point at an arm name: the base 'fitted' (E136's A1 on E175's runner; the point's four
    coordinates are the read's `z`), the depletion's kwargs as sorted pairs (E181's `Spec.arm`'s form) and the label
    'dep' where it has one."""
    kws = arm_kws(point)
    desc = (f"E136's A1 at aplpn {point['z']['aplpn']:.6g}, kckc {point['z']['kckc']:.6g}, inhadd "
            f"{point['z']['inhadd']:.6g}, inhsc {point['z']['inhsc']:.6g}"
            + (f"; bouton depletion at release probability {point['p']:.6g}, recovery over {point['tau']:g} s"
               if kws else ''))
    return P.Arm(str(arm), E181.FITTED, 'dep' if kws else '', tuple(sorted(kws.items())), desc)


def point_z4(point: Mapping) -> Dict[str, float]:
    """The point's four coordinates of E136's A1 (the read's `z`)."""
    return {k: float(point['z'][k]) for k in E136_COORDS}


def pulse_kws(pulse: Optional[float]) -> dict:
    """E175's `simulate_read` kwargs of a pulse: none at the flies' pulses; at the half second E181's `half_kws` (the
    onset window and no record, so that its stages are E134's reading of the whole 0.5 s)."""
    if pulse is None:
        return {}
    return E181.half_kws(E181.make_spec(E181.FITTED, pulse=float(pulse)))


def points_dir() -> Path:
    d = out_dir() / 'points'
    d.mkdir(parents=True, exist_ok=True)
    return d


def load_point(name: str) -> Optional[dict]:
    """A point's record from points/<name>.json (None if absent)."""
    p = points_dir() / f'{name}.json'
    fresh(points_dir())
    return json.loads(p.read_text()) if p.exists() else None


def write_point(point: Mapping) -> dict:
    """points/<name>.json written once: the same record again is kept; another record under a written name is
    refused (RuntimeError)."""
    name = str(point['name'])
    old = load_point(name)
    rec = _js(dict(point))
    if old is not None:
        keys = ('name', 'z', 'p', 'tau')
        if any(json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True) for k in keys):
            raise RuntimeError(f'{name}: a point of that name is written with other coordinates')
        return old
    rec.update(written=_now(), written_host=_host())
    _write_json(points_dir() / f'{name}.json', rec)
    return rec


# ---------------------------------------------------------------------------
# the planned rows (the lock fixes them all; the budgets cap what is listed)

def _row(wave: str, arm: str, panel: str, wiring: str, check: str = '') -> dict:
    point, pulse = point_of_arm(arm)
    return dict(tag=tag_of(arm, panel, wiring), wave=wave, arm=arm, point=point, panel=panel, wiring=wiring,
                pulse=read_pulse(panel, pulse), check=check)


def identity_rows() -> List[dict]:
    """Step I's rows (made by --part identity, never by a lane)."""
    return [dict(tag=f'identity-{k}', wave='I', arm=d['arm'], point=f'identity-{k}', panel=PANEL,
                 wiring=IDENTITY_WIRING, pulse=FLIES_PULSE, check=k) for k, d in IDENTITIES.items()]


def call_rows(k: int, run: str = 'fit') -> List[dict]:
    """A call's two rows, real then M1."""
    arm = arm_of(call_point(k, run), FIT_RUNS[run]['pulse'])
    return [_row(FIT_RUNS[run]['wave'], arm, PANEL, w) for w in FIT_WIRINGS]


def point_rows(run: str = 'fit') -> List[dict]:
    """Step 2's rows (wave 'P'; 'X' for the twin): the run's point on T, megamat at 3 s then at 0.5 s."""
    pt = FIT_RUNS[run]['point']
    wave = 'P' if run == 'fit' else 'X'
    return ([_row(wave, arm_of(pt), PANEL, w) for w in T_WIRINGS]
            + [_row(wave, arm_of(pt, HALF_PULSE), PANEL, w) for w in T_WIRINGS])


def panel_rows() -> List[dict]:
    """Step 3's 26 rows (wave 'G'): megamat on P1 and P2 at 3 s, then validation2 and the mixtures at 3 s and the
    APL16 input at 2 s, each on the eight wirings, T before S (E181's step-2 order)."""
    pt = FIT_RUNS['fit']['point']
    rows = [_row('G', arm_of(pt), PANEL, w) for w in OTHER_S]
    for p in HELD_OUT_PANELS + (APL16,):
        rows += [_row('G', arm_of(pt), p, w) for w in ALL_WIRINGS]
    return rows


def half_panel_rows() -> List[dict]:
    """Step 3h's 24 rows (wave 'H'): validation2, the mixtures and the APL16 input at 0.5 s on the eight wirings."""
    pt = FIT_RUNS['fit']['point']
    return [_row('H', arm_of(pt, HALF_PULSE), p, w) for p in HALF_PANELS for w in ALL_WIRINGS]


def planned_rows() -> List[dict]:
    """Every row the lock plans, in the list's order: step I, the fit's calls, step 2, step 3, step 3h, the twin's
    calls and its point (388; the budgets cap what is listed)."""
    rows = identity_rows()
    rows += [r for k in range(MAX_CALLS) for r in call_rows(k, 'fit')]
    rows += point_rows('fit') + panel_rows() + half_panel_rows()
    rows += [r for k in range(MAX_CALLS) for r in call_rows(k, 'twin')]
    rows += point_rows('twin')
    return rows


# ---------------------------------------------------------------------------
# the search (E136's, by import; deterministic given the losses)

def clip(zv: Sequence[float]) -> Tuple[Tuple[float, ...], float]:
    """Coordinates clipped to E136's BOUNDS (the four, E136's `clip_coords`) and the depletion's DEP_BOUNDS, with E136's
    bound penalty (one one-fly unit per BOUND_PENALTY_PER of overshoot, summed)."""
    from experiments import E136_stage_population_fit as F
    z4, pen = F.clip_coords(E136_COORDS, list(zv)[:len(E136_COORDS)])
    v = float(list(zv)[len(E136_COORDS)])
    c = float(min(max(v, DEP_BOUNDS[0]), DEP_BOUNDS[1]))
    return tuple(z4) + (c,), float(pen + abs(v - c) / F.BOUND_PENALTY_PER)


def bounds() -> Dict[str, Tuple[float, float]]:
    """Each coordinate's bounds: E136's for the four, DEP_BOUNDS for the depletion."""
    from experiments import E136_stage_population_fit as F
    return dict({k: tuple(F.BOUNDS[k]) for k in E136_COORDS}, dep=DEP_BOUNDS)


def at_bound(zc: Sequence[float]) -> List[str]:
    """The coordinates at a bound (E136's `at_bound` for the four; the depletion within E136's AT_BOUND_REL)."""
    from experiments import E136_stage_population_fit as F
    out = F.at_bound(E136_COORDS, list(zc)[:4])
    tol = float(np.log1p(F.AT_BOUND_REL))
    v = float(zc[4])
    if v - DEP_BOUNDS[0] <= tol:
        out.append('dep low')
    if DEP_BOUNDS[1] - v <= tol:
        out.append('dep high')
    return out


def start_point(lock181: Optional[Mapping] = None) -> Dict[str, float]:
    """The search's start: the fitted model's four coordinates (E181's lock's 'fitted', E175's) and 'dep' 0 (release
    probability 0.01, E177's setting)."""
    lk = lock181 if lock181 is not None else E181.require_lock(check=False)
    return dict(E181.lock_z(lk, E181.FITTED), dep=0.0)


def first_steps() -> np.ndarray:
    """E136's FIRST_STEP for the four and DEP_FIRST_STEP for the depletion, in COORDS' order."""
    from experiments import E136_stage_population_fit as F
    return np.array([F.FIRST_STEP[k] for k in E136_COORDS] + [DEP_FIRST_STEP], dtype=float)


class Diverged(RuntimeError):
    """The recorded calls and the search disagree (a call recorded at a place the search does not propose)."""


def search(evaluate: Callable[[int, Tuple[float, ...], str, int], float], x0: Sequence[float],
           steps: Sequence[float], max_calls: int = MAX_CALLS) -> dict:
    """E136's search (`fit_arm`'s): Nelder-Mead from `x0` with the initial simplex x0 + steps, E136's XATOL and FATOL,
    at most `max_calls` calls (scipy's maxfev; a call to a point already evaluated, after clipping, costs no read: E136's
    memo); a point outside the bounds evaluated at the clipped point plus the bound penalty (`clip`); then, where
    RESTART_MIN_LEFT or more calls are left, one restart from the best point of the first run (the lowest loss without
    the penalty, the first such in call order) with half the steps and the calls left. `evaluate(k, zc, run, call)`
    gives the loss of new point k (its clipped coordinates `zc`, 'first' or 'restart', the search's call number), and is
    called in order k = 0, 1, ...; deterministic given its values. Returns the points in order (k, z, run, call, loss),
    the number of calls, whether and from which point it restarted, the best point and the messages."""
    from scipy.optimize import minimize
    from experiments import E136_stage_population_fit as F
    memo: Dict[Tuple[float, ...], float] = {}
    order: List[dict] = []
    calls = {'n': 0}
    state = {'run': 'first'}

    def f(zv: np.ndarray) -> float:
        calls['n'] += 1
        zc, bpen = clip(zv)
        if zc not in memo:
            k = len(order)
            loss = float(evaluate(k, zc, state['run'], calls['n']))
            memo[zc] = loss
            order.append(dict(k=k, z=list(zc), run=state['run'], call=calls['n'], loss=loss))
        return memo[zc] + bpen

    def run_nm(x: np.ndarray, st: np.ndarray, n: int):
        simplex = np.vstack([x] + [x + st[i] * np.eye(len(x))[i] for i in range(len(x))])
        return minimize(f, x, method='Nelder-Mead',
                        options=dict(maxfev=int(n), initial_simplex=simplex, xatol=F.XATOL, fatol=F.FATOL))

    x0 = np.asarray(x0, dtype=float)
    steps = np.asarray(steps, dtype=float)
    res = run_nm(x0, steps, max_calls)
    messages = [str(res.message)]
    left = int(max_calls) - calls['n']
    restarted, restart_from = False, None
    if left >= F.RESTART_MIN_LEFT and order:
        best1 = min(order, key=lambda o: o['loss'])
        restart_from = int(best1['k'])
        state['run'] = 'restart'
        res2 = run_nm(np.asarray(best1['z'], dtype=float), steps / 2.0, left)
        messages.append(str(res2.message))
        restarted = True
    best = min(order, key=lambda o: o['loss']) if order else None
    return dict(order=order, n_calls=calls['n'], n_points=len(order), restarted=restarted, restart_from=restart_from,
                best=best, messages=messages, calls_left=int(max_calls) - calls['n'])


class CallRecord:
    """The shared record of a run's calls (calls_<run>.json; one writer, the driver holding the run's claim): per new
    point of the search in order its index k, point name, coordinates as clipped (exact floats), the search's run
    ('first' / 'restart') and call number, its state ('listed' / 'scored'), and once scored its loss and readings.
    `expect(k, zc, run)` is the replay's check: a recorded call k must have the coordinates and run the search
    proposes (Diverged otherwise)."""

    def __init__(self, path: Path, run: str = 'fit'):
        self.path, self.run = Path(path), run
        fresh(self.path.parent)
        self.rec = _read_json(self.path) or dict(run=run, points=[], created=_now(), created_host=_host())
        if self.rec.get('run') != run:
            raise ValueError(f"{self.path.name} is the record of {self.rec.get('run')!r}, not {run!r}")

    @property
    def points(self) -> List[dict]:
        return self.rec['points']

    def save(self) -> None:
        self.rec.update(time=_now(), host=_host())
        _write_json(self.path, self.rec)

    def expect(self, k: int, zc: Sequence[float], run: str) -> Optional[dict]:
        """The recorded call k (None if not recorded yet; then k must be the next index), checked against the search's
        proposal."""
        pts = self.points
        if k < len(pts):
            r = pts[k]
            if [float(x) for x in r['z_clipped']] != [float(x) for x in zc] or r['run'] != run:
                raise Diverged(f"{self.run} call {k}: recorded at {r['z_clipped']} ({r['run']}), the search proposes "
                               f"{list(zc)} ({run}); the record and the search disagree (numpy "
                               f"{self.rec.get('numpy')} / {np.__version__})")
            return r
        if k != len(pts):
            raise Diverged(f'{self.run} call {k}: {len(pts)} calls recorded')
        return None

    def add(self, k: int, zc: Sequence[float], run: str, call: int, point: str) -> dict:
        """Records new call k as listed (before its rows are listed)."""
        import scipy
        if self.expect(k, zc, run) is not None:
            raise RuntimeError(f'{self.run} call {k} is recorded already')
        r = dict(k=int(k), point=point, z_clipped=[float(x) for x in zc], z=dict(zip(COORDS, [float(x) for x in zc])),
                 run=run, call=int(call), state='listed', listed=_now(), listed_host=_host())
        self.points.append(r)
        self.rec.setdefault('numpy', np.__version__)
        self.rec.setdefault('scipy', scipy.__version__)
        self.save()
        return r

    def score(self, k: int, values: Mapping) -> dict:
        """Records call k's loss and readings (state 'scored')."""
        r = self.points[k]
        if r['state'] == 'scored':
            raise RuntimeError(f'{self.run} call {k} is scored already')
        r.update(_js(dict(values)))
        r.update(state='scored', scored=_now(), scored_host=_host())
        self.save()
        return r


def calls_path(run: str = 'fit') -> Path:
    return out_dir() / f'calls_{run}.json'


def state_path(run: str = 'fit') -> Path:
    return out_dir() / f'state_{run}.json'


# ---------------------------------------------------------------------------
# step 0 (pure rules; the readers below)

def step0_rule(shares: Mapping[str, Optional[float]], e200_b: Optional[bool], firm: float = FIRM_SHARE) -> dict:
    """The stop rule (pure): with every setting's share of resamples keeping 'megamat only' read, the fit is made only
    if at least one is under `firm`, and not if E200 has reported (b). 'open' True (made), False (stopped: outcome (z)),
    None (a share is missing: step 0 waits)."""
    missing = [k for k in STEP0_SETTINGS if shares.get(k) is None]
    if e200_b:
        return dict(open=False, why="E200 has reported its outcome (b): megamat's fit at the flies' pulses is not made",
                    under=[], missing=missing)
    if missing:
        return dict(open=None, why=f'the shares of {missing} are not read yet', under=[], missing=missing)
    under = [k for k in STEP0_SETTINGS if float(shares[k]) < float(firm)]
    if under:
        return dict(open=True, why=f"'megamat only' does not stand firmly at {under} (under {firm} of the resamples)",
                    under=under, missing=[])
    return dict(open=False, why=f"'megamat only' stands firmly at all three settings ({firm} or more of the resamples)",
                under=[], missing=[])


def megamat_only_share(row: Mapping) -> Optional[float]:
    """The share of resamples whose class is 'megamat only' in one of E182's class-share rows (`share_row`'s columns):
    its 'shares' JSON's entry (0 where absent), else 'share_scored' where the scored class is 'megamat only'."""
    s = row.get('shares')
    if isinstance(s, str) and s.strip().startswith('{'):
        return float(json.loads(s).get(MEGAMAT_ONLY, 0.0))
    if isinstance(s, Mapping):
        return float(s.get(MEGAMAT_ONLY, 0.0))
    if str(row.get('cls_scored')) == MEGAMAT_ONLY and row.get('share_scored') is not None:
        return float(row['share_scored'])
    return None


STEP0_KINDS: Tuple[str, ...] = ('e139@0.030', 'e139')   # E201's kind at the bar of record; E182's form


def shares_from_table(tab: pd.DataFrame) -> Dict[str, dict]:
    """Per setting of STEP0_SETTINGS its 'megamat only' share from a class-share table (pure): E201's class_shares.csv
    (kind 'e139@0.030': E139's class against the family at E181's bar of record, the classes as scored) or E182's form
    (kind 'e139'), the first of STEP0_KINDS the setting has; its other bars beside. {} for a setting without a row."""
    out: Dict[str, dict] = {}
    if tab is None or not len(tab) or 'setting' not in tab or 'kind' not in tab:
        return out
    for key, arm in STEP0_SETTINGS.items():
        x = tab[tab['setting'].astype(str) == f'{arm}@flies']
        kinds = x['kind'].astype(str)
        kind = next((k for k in STEP0_KINDS if (kinds == k).any()), None)
        if kind is None:
            continue
        r = x[kinds == kind].iloc[0].to_dict()
        beside = [{c: q.get(c) for c in ('kind', 'cls_scored', 'share_scored', 'read_as', 'stands', 'near_tie')}
                  for q in x[kinds.str.startswith('e139@') & (kinds != kind)].to_dict('records')]
        out[key] = dict(setting=f'{arm}@flies', kind=kind, share=megamat_only_share(r), cls_scored=r.get('cls_scored'),
                        share_scored=r.get('share_scored'), read_as=r.get('read_as'), stands=r.get('stands'),
                        near_tie=r.get('near_tie'), at_threshold=r.get('at_threshold'), beside=beside)
    return _js(out)


def e201_dir(fallback: bool = False) -> Path:
    """E201's results folder, or with `fallback` this experiment's step0_e201/ (E201's reader run here)."""
    return out_dir() / 'step0_e201' if fallback else _results(E201_RESULTS)


def e201_shares(fallback: bool = False) -> dict:
    """E201's shares for the three settings once its score is out (its classes.json, under its committed lock): from
    its class_shares.csv (`shares_from_table`), with its letter ('outcome' 'letter': (a) all three stand firmly, (b)
    not). {'status': 'not out'} before. With `fallback`, the same files of E201's reader run in this experiment's
    folder (`run_e201_reader`)."""
    d = e201_dir(fallback)
    fresh(d)
    cls = _read_json(d / 'classes.json')
    if not cls:
        return dict(status='not out', source=str(d))
    files = [d / n for n in ('class_shares.csv', 'classes.json', 'step0.json', 'lock.json') if (d / n).exists()]
    found = shares_from_table(pd.read_csv(d / 'class_shares.csv')) if (d / 'class_shares.csv').exists() else {}
    letter = (cls.get('outcome') or {}).get('letter')
    status = 'out' if all(k in found for k in STEP0_SETTINGS) else (
        "out, (z): E201's identity fails" if letter == 'z' else 'out, the three settings not found')
    return _js(dict(status=status, source=str(d), fallback=bool(fallback), shares=found, letter=letter,
                    e202_step0=(cls.get('outcome') or {}).get('e202_step0'),
                    files={f.name: _sha256_file(f) for f in files}, lock_sha256=cls.get('lock_sha256')))


def run_e201_reader(log=print) -> dict:
    """Step 0's fallback ("otherwise the same reader on those three"): E201's committed reader (E182's, unchanged) run
    here, its folders pointed at results/.../step0_e201/ and outputs/.../step0_e201/ (E201's DIRS test hooks) with its
    committed lock copied there, so that nothing is written to E201's folders: its parts read, step0, c and score. No
    simulation. Refused once E201's own score is out (then step 0 reads that)."""
    from experiments import E201_pulse_falls_fly_sampling as E201
    if e201_shares().get('status') != 'not out':
        raise RuntimeError("E201's score is out: step 0 reads its shares (--part step0)")
    res, loc = e201_dir(True), local_dir('step0_e201')
    res.mkdir(parents=True, exist_ok=True)
    old = dict(E201.DIRS)
    E201.DIRS.update(results=res, local=loc)
    try:
        text = E201.LOCK_COPY.read_text()
        if not (res / E201.LOCK_NAME).exists() or (res / E201.LOCK_NAME).read_text() != text:
            (res / E201.LOCK_NAME).write_text(text)
        for part in ('read', 'step0', 'c', 'score'):
            log(f'{LABEL} step 0 fallback: E201 --part {part}, {_now()}')
            if part == 'c' and not _read_json(res / 'step0.json').get('identity'):
                log(f"{LABEL} step 0 fallback: E201's identity fails here; its score gives (z)")
                E201.PARTS['score'](log=log)
                break
            E201.PARTS[part](log=log)
    finally:
        E201.DIRS.clear()
        E201.DIRS.update(old)
    return e201_shares(True)


def letter_in(rec: Mapping) -> Tuple[bool, Optional[str]]:
    """(found, the first letter) of a score record (pure): its 'letter' or 'first', at the top or under 'outcome',
    'letters' or 'outcomes' (E201's classes.json 'outcome' 'letter', E198's score.json 'letters' 'first'); (False,
    None) where none is found."""
    for blk in (rec, rec.get('outcome'), rec.get('letters'), rec.get('outcomes')):
        if isinstance(blk, Mapping):
            for k in ('letter', 'first'):
                if k in blk and (blk[k] is None or isinstance(blk[k], str)):
                    return True, blk[k]
    return False, None


def e200_reported_b() -> dict:
    """Whether E200 has reported its outcome (b): its score.json (or classes.json) letter (`letter_in`), where written.
    A record whose letter cannot be found is 'readable' False (step 0 then waits)."""
    d = _results(E200_RESULTS)
    fresh(d)
    for name in ('score.json', 'classes.json'):
        rec = _read_json(d / name)
        if rec:
            found, first = letter_in(rec)
            return dict(reported=bool(found and first is not None), readable=found, first=first,
                        b=bool(found and first == 'b'), file=name, sha256=_sha256_file(d / name))
    return dict(reported=False, readable=True, first=None, b=False, file=None)


# ---------------------------------------------------------------------------
# the falls, the outcomes and the gates (pure)

def falls_of(change: Optional[float], bar: float = BAR, bar_3s: Optional[float] = None) -> dict:
    """A change from the fitted model (pure): 'falls' (under -bar), 'beyond_both' (under -bar_3s as well) and 'near_tie'
    (a fall between the two bars); None-valued while the change is not read."""
    if change is None or not np.isfinite(float(change)):
        return dict(read=False, falls=None, beyond_both=None, near_tie=None, change=None)
    c = float(change)
    falls = bool(c < -float(bar))
    both = bool(falls and (bar_3s is None or c < -float(bar_3s)))
    return dict(read=True, falls=falls, beyond_both=both, near_tie=bool(falls and not both), change=c,
                bar=float(bar), bar_3s=None if bar_3s is None else float(bar_3s))


# the classes in which "a stage or a panel pays" (outcome (b)): the held-out panels ('megamat only'), a megamat stage, or
# another view of a stage; 'does not improve' and 'no class' turn no letter (OPEN_POINTS class_letters)
PAYS_CLASSES: Tuple[str, ...] = ('megamat only', "one stage at another's cost", "strength at another view's cost")


def outcome_letters(step0: Mapping, identity: str, fall: Mapping, cls: Optional[Mapping], flags: Optional[Sequence[str]],
                    halves_disagree: Optional[bool]) -> dict:
    """The outcomes (pure): the first of (z), (a), (b), (c) that applies, (d) and (e) beside.
    - (z) step 0 stops it (`step0['open']` False), or step I fails (E198's convention; OPEN_POINTS identity_z);
    - (c) no fall on T against half b at 3 s (`fall`, `falls_of`);
    - (a) it falls beyond both bars and holds (`cls['cls']` 'holds', E181's class at the flies' pulses);
    - (b) it falls, and a stage or a panel pays (a class of PAYS_CLASSES: what pays named);
    - a fall between the bars that holds is given no letter (OPEN_POINTS gap_letter), named;
    - (d) beside: a near-tie (a fall between the bars) or halves that disagree (`halves_disagree`);
    - (e) beside: a realism flag on an APL16 read (`flags`: the flagged reads; None until all are read).
    The letter is None while what it needs is not read."""
    if step0.get('open') is False:
        first, why = 'z', str(step0.get('why'))
    elif identity == 'failed':
        first, why = 'z', 'an identity of step I fails'
    elif step0.get('open') is not True:
        first, why = None, f"step 0 is not read ({step0.get('why')})"
    elif identity != 'exact':
        first, why = None, f'step I is {identity}'
    elif not fall.get('read'):
        first, why = None, "step 2's point on T is not read"
    elif not fall.get('falls'):
        first, why = 'c', f"no fall on T against half b (change {fall.get('change'):+.4f}, bar {fall.get('bar')})"
    elif cls is None or cls.get('status') != 'read':
        first, why = None, f"the point falls (change {fall['change']:+.4f}); its class is not read " \
                           f"({(cls or {}).get('status', 'step 3 not read')})"
    elif cls.get('cls') == 'holds':
        if fall.get('beyond_both'):
            first, why = 'a', f"it falls beyond both bars (change {fall['change']:+.4f}) and holds"
        else:
            first, why = None, (f"it falls between the bars (change {fall['change']:+.4f}) and holds: (a) needs both "
                                "bars; named, no letter (OPEN_POINTS gap_letter)")
    elif cls.get('cls') in PAYS_CLASSES:
        first, why = 'b', f"it falls, and {E181._pays(cls) or cls.get('stage_worse') or cls.get('cls')} pays " \
                          f"(class {cls.get('cls')!r})"
    else:
        first, why = None, (f"it falls; its class {cls.get('cls')!r} is neither 'holds' nor one where a stage or a "
                            "panel pays: named, no letter (OPEN_POINTS class_letters)")
    d = None
    if fall.get('read'):
        d = bool(fall.get('near_tie')) or bool(halves_disagree)
    e = None if flags is None else bool(len(flags))
    return dict(first=first, why=why, d=d, e=e, near_tie=fall.get('near_tie'), halves_disagree=halves_disagree,
                flagged=list(flags or []), cls=(cls or {}).get('cls'), pays=E181._pays(cls) if cls else [])


def gates_of(state: Mapping) -> Dict[str, Optional[bool]]:
    """Which gated waves the record opens (pure on `state`: 'fit_done', 'fall' (`falls_of`'s), 'holds', 'twin_done'):
    'P' once the fit is done; 'G' and 'W' on a fall at 3 s on T against half b; 'H' only on a hold (E181's class
    'holds'); 'X' once the twin is done. A wave whose gate is not read is None."""
    fall = state.get('fall') or {}
    f = fall.get('falls') if fall.get('read') else None
    holds = state.get('holds')
    return dict(P=bool(state.get('fit_done')), G=f, W=f, H=None if holds is None else bool(f and holds),
                X=bool(state.get('twin_done')) if f else (None if f is None else False))


def pulse_only(fit_change_3s: Optional[float], twin_change_3s: Optional[float], bar: float = BAR) -> Optional[bool]:
    """"A fall is named the pulse's only beyond the twin's by the bar" (pure): the fit's point at 3 s lies under the
    twin's point at 3 s (each a change from the fitted model on T against half b) by more than `bar`."""
    if fit_change_3s is None or twin_change_3s is None:
        return None
    return bool(float(fit_change_3s) - float(twin_change_3s) < -float(bar))


# ---------------------------------------------------------------------------
# the code a read rests on (E175's and E181's form): a lane needs step I made for its code state

CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E175_lock.json', 'experiments/E181_lock.json',
    'experiments/E177_bouton_depletion_pulses.py') + tuple(f for f in E181.CODE_FILES)
_STATE: Dict[str, object] = {}


def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """E175's `code_state` over CODE_FILES (or `files`): each file's sha256, olfsysm's build (its source_sha256) and
    `digest`, the same on every host at the same code and olfsysm sources (so step I is shared by digest)."""
    return P.code_state(CODE_FILES if files is None else files, root, build_sha256)


def current_state() -> dict:
    """The code state of this process, read once (a lane runs the code it imported at its start)."""
    if not _STATE:
        _STATE.update(code_state())
    return dict(_STATE)


def lane_code_state() -> dict:
    """The code state a lane, the driver or step I runs: `code_state` before and after the read path's modules are
    imported, which must agree (RuntimeError otherwise); kept as this process's. A checkout with uncommitted changes to
    any of CODE_FILES is refused (the reads' provenance is the commit)."""
    import importlib
    import subprocess
    before = code_state()
    for f in CODE_FILES:
        if f.endswith('.py') and f != SCRIPT:
            importlib.import_module(f[:-len('.py')].replace('/', '.'))
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    try:
        dirty = subprocess.run(['git', '-C', str(H.HERE), 'status', '--porcelain', '--', *CODE_FILES],
                               capture_output=True, text=True, timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        dirty = ''
    if dirty:
        raise RuntimeError(f'the checkout has uncommitted changes to the read path: {dirty[:300]}')
    _STATE.clear()
    _STATE.update(state)
    return state


# ---------------------------------------------------------------------------
# step I

def identity_point(key: str, lock: Mapping) -> dict:
    """Step I's point of a check from the lock: 'e175' the fitted model's four coordinates without a depletion; 'e181'
    E181's cell at 3141's four with the depletion at 0.03 (as written, recovery 1 s)."""
    d = IDENTITIES[key]
    z = {k: float(v) for k, v in lock['identities']['z'][key].items()}
    return make_point(f'identity-{key}', z, d['p'])


def definition_rows(arm: 'P.Arm', z: Mapping[str, float], info: Mapping, base: Mapping) -> List[dict]:
    """Step I's beside rows of the arm's definition against the saved read's run.json (E181's `definition_rows` on
    E175's Arm): its kwargs and its coordinates, the number of keys whose values differ (exact)."""
    rows = []
    for item, mine, saved in (('arm kwargs', arm.kwargs(), info.get('arm_kws')), ('coordinates', dict(z),
                                                                                 info.get('z'))):
        if saved is None:
            rows.append(dict(base, kind='beside', gate=False, item=item, differ=1, value='not in the saved run'))
            continue
        keys = set(mine) | set(saved)
        n = sum(1 for k in keys if k not in mine or k not in saved or float(mine[k]) != float(saved[k]))
        rows.append(dict(base, kind='beside', gate=False, item=item, differ=int(n),
                         value=json.dumps({k: float(v) for k, v in mine.items()})[:300]))
    return rows


def identity_dirs(key: str) -> List[Path]:
    """Where a check's saved run is: E175's or E181's read folders."""
    return P.read_dirs() if IDENTITIES[key]['against'] == E175_RESULTS else E181.read_dirs()


def identity_one(key: str, lock: Mapping, log=print) -> List[dict]:
    """One check of step I through this experiment's path (E175's `simulate_read` of `make_arm` at the point's four
    coordinates, megamat's 3 s pulse, on the hemibrain's wiring) against the saved run it must return, as E198's and
    E181's `identity_one`: E178's `compare_run` (the gate rows: counts and responses; the window rows; the spike times
    where saved), E181's `hold_rows` (to a relative 1e-12) and the definition rows (`definition_rows`)."""
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as E178
    from kcq import stage_readings as R
    d = IDENTITIES[key]
    tag = d['against_tag']
    dirs = identity_dirs(key)
    pt = identity_point(key, lock)
    arm = make_arm(d['arm'], pt)
    z = point_z4(pt)
    info = E181.saved_info(tag, dirs)
    D.check_memory()
    rr = P.simulate_read(arm, PANEL, IDENTITY_WIRING, z, label=f'{LABEL} identity {key}')
    base = dict(check=key, name=d['arm'], wiring=IDENTITY_WIRING, panel=PANEL, against=f"{d['against']}:{tag}",
                pulse=rr['pulse'], seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], ref_host=info.get('host'),
                ref_time=info.get('time'))
    spikes = P.load_spike_times(tag, dirs)
    rows = E178.compare_run(rr, tag, dirs, base, spikes=spikes)
    if spikes is None and info:
        rows += [dict(base, kind='beside', gate=False, item=f'{c} spike times', differ=1,
                      value='the saved spike times not found') for c in R.CONDITIONS]
    if info:
        rows += E181.hold_rows(rr['hold'], info, base)
    rows += definition_rows(arm, z, info, base)
    del rr
    gc.collect()
    return rows


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """Step I for the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those an amendment was written over (E190's `_lock_chain`), so that
    a record made under the lock before an amendment stays in force under it."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def identity_state(lock: Optional[Mapping] = None, digest: Optional[str] = None,
                   which: Sequence[str] = IDENTITY_KEYS) -> str:
    """'exact', 'failed' (outcome (z)), 'differs' (an error of the path: the lanes stop) or 'missing', under the lock for
    the code state `digest` (the running code's by default; E198's `states_of` and `combine_states`)."""
    from experiments import E198_pulse_bar_panels as E198
    lock = lock if lock is not None else require_lock(check_git=False)
    digest = str(digest if digest is not None else current_state()['digest'])
    fresh(out_dir())
    rec = _read_json(identity_paths(digest)[1])
    return E198.combine_states(E198.states_of(rec, _lock_chain(lock), digest, which))


def part_identity(which: Sequence[str] = IDENTITY_KEYS, log=print) -> dict:
    """Step I under the committed lock for the code as it stands (`lane_code_state`), as E198's `part_identity`: each
    check of `which` not yet exact under this lock and code state made (`identity_one`) and recorded as it ends in
    identity_<digest[:12]>.json (per check E198's `identity_summary`, the lock's sha256 and the code digest; the code
    state and the model's provenance) and its rows in the .csv; a check not exact is made again, its earlier record
    kept under 'before'. An exception is recorded as a failed check with its traceback. Returns the record."""
    from experiments import E134_population_baseline as B
    from experiments import E198_pulse_bar_panels as E198
    lock = require_lock()
    state = lane_code_state()
    digest = str(state['digest'])
    cp, jp = identity_paths(digest)
    fresh(out_dir())
    chain = _lock_chain(lock)
    rec = _read_json(jp)
    if not rec or rec.get('code_digest') != digest:
        rec = dict(part='identity', script=SCRIPT, code_digest=digest, code_state=state, gate=IDENTITY_GATE, checks={})
    old_rows = pd.read_csv(cp) if cp.exists() else pd.DataFrame()
    for k in which:
        st = E198.states_of(rec, chain, digest, (k,))[k]
        if st == 'exact':
            log(f'{LABEL} identity {k}: exact under this lock and code state {digest[:12]}; not made again')
            continue
        t0 = time.time()
        r = dict(lock_sha256=lock['sha256'], code_digest=digest, host=_host(), time=_now(),
                 threads=os.environ.get('OMP_NUM_THREADS'), words=IDENTITIES[k]['words'], **_commits())
        try:
            rows = identity_one(k, lock, log)
            r.update(E198.identity_summary(rows))
            tab = pd.DataFrame([dict(x, code_digest=digest, lock_sha256=lock['sha256'], host=_host(), time=_now())
                                for x in rows])
            old_rows = pd.concat([old_rows[old_rows.check.astype(str) != k] if len(old_rows) else old_rows, tab],
                                 ignore_index=True, sort=False)
            P._put(cp, lambda q: old_rows.to_csv(q, index=False))
        except (RuntimeError, ValueError, FileNotFoundError, KeyError, AssertionError) as e:
            r.update(exact=False, error=f'{type(e).__name__}: {e}'[:2000], traceback=traceback.format_exc()[-4000:])
        r['seconds_total'] = round(time.time() - t0, 1)
        if (rec['checks'].get(k) or {}):
            r['before'] = {kk: v for kk, v in rec['checks'][k].items() if kk != 'before'}
        rec['checks'][k] = r
        states = E198.states_of(rec, chain, digest, IDENTITY_KEYS)
        rec.update(states={kk: states.get(kk) for kk in IDENTITY_KEYS},
                   state=E198.combine_states(E198.states_of(rec, chain, digest, IDENTITY_KEYS)),
                   lock_sha256=lock['sha256'], time=_now(), host=_host())
        _write_json(jp, rec)
        log(f"{LABEL} identity {k}: {E198.check_state(r)} (gate rows failed {len(r.get('failed') or [])}, windows "
            f"{len(r.get('windows_differ') or [])}, hold {len(r.get('hold_differ') or [])}, spike times "
            f"{len(r.get('spikes_differ') or [])}, last-bit rows {len(r.get('last_bits') or [])}), "
            f"{r['seconds_total']:.0f} s{', ' + r['error'] if 'error' in r else ''}")
        for x in r.get('last_bits') or []:
            log(f'{LABEL} identity {k}: a last-bit row (gating nothing; name it with both hosts): {x}')
    if 'model' not in rec:
        rec['model'] = H.model_provenance(orn_deltas=B.panel_input(PANEL))
        _write_json(jp, rec)
    log(f"{LABEL} identity: step I is {rec.get('state')} for the code state {digest[:12]} ({rec.get('states')})")
    return rec


# ---------------------------------------------------------------------------
# the read list

READ_LIST = 'read_list.csv'


def read_list() -> pd.DataFrame:
    """Every listed row (read_list.csv; the folder made `fresh` first), every column as text but 'order' and
    'pulse'."""
    fresh(out_dir())
    p = out_dir() / READ_LIST
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    df['pulse'] = df['pulse'].astype(float)
    return df


def budget_of(waves: Sequence[str]) -> int:
    """The budget in force for a list holding `waves`: BUDGET, or BUDGET_TWIN once a twin's wave is listed."""
    return BUDGET_TWIN if any(w in TWIN_WAVES for w in waves) else BUDGET


def check_budget(df: pd.DataFrame, budgets: Optional[Mapping[str, int]] = None) -> None:
    """RuntimeError where the list passes its budget (`budget_of`: 230 without the twin's waves; 400 with them; the
    reads of waves other than the twin's at most 230 either way) or a wave's."""
    budgets = {w: int(d['budget']) for w, d in WAVES.items()} if budgets is None else dict(budgets)
    waves = list(df['wave'].astype(str)) if len(df) else []
    over = {w: n for w, n in pd.Series(waves, dtype=str).value_counts().to_dict().items() if n > budgets.get(w, 0)}
    main = sum(1 for w in waves if w not in TWIN_WAVES)
    if len(waves) > budget_of(waves) or main > BUDGET or over:
        raise RuntimeError(f"the read list would pass the budget ({len(waves)} of {budget_of(waves)}; {main} outside "
                           f"the twin of {BUDGET}) or a wave's ({over})")


def append_reads(rows: Sequence[Mapping], budgets: Optional[Mapping[str, int]] = None) -> pd.DataFrame:
    """Adds rows to the read list after the last (a tag listed before kept as it is), refusing past a budget
    (`check_budget`). Returns the list."""
    old = read_list()
    have = set(old['tag']) if len(old) else set()
    new, seen = [], set()
    for r in rows:
        if r['tag'] in have or r['tag'] in seen:
            continue
        seen.add(r['tag'])
        new.append({k: ('' if r.get(k) is None else r.get(k)) for k in LIST_COLUMNS})
    if not new:
        return old
    start = int(old['order'].max()) + 1 if len(old) else 0
    stamp = dict(listed=_now(), listed_host=_host(), listed_commit=str(H.code_commits().get('queue_commit', '')))
    for i, r in enumerate(new):
        r.update(order=start + i, **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS))], ignore_index=True)
    df['order'] = df['order'].astype(int)
    check_budget(df, budgets)
    tmp = out_dir() / f'.{READ_LIST}.{_host()}.{os.getpid()}.tmp'
    df[list(LIST_COLUMNS)].to_csv(tmp, index=False)
    os.replace(tmp, out_dir() / READ_LIST)
    return df


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed row is one of the lock's planned rows with its keys, and the list within its
    budgets."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    for r in rl.to_dict('records'):
        f = fixed.get(r['tag'])
        if f is None or any(str(f[k]) != str(r[k]) for k in LIST_KEYS if k not in ('tag', 'pulse')) or \
                float(f['pulse']) != float(r['pulse']):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")
    check_budget(rl)


def reads_table() -> pd.DataFrame:
    """The done reads: every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    return P.reads_table(out_dir())


def hold_fails(row: Mapping) -> bool:
    """E198's `hold_fails` (E175's `failed_holds` rule): at a bound, or a rate more than E136's HOLD_TOL from target."""
    from experiments import E198_pulse_bar_panels as E198
    return E198.hold_fails(row)


def hold_penalty(rows: Sequence[Mapping]) -> float:
    """E136's hold penalty on the reads of a call (`hold_penalty`'s rule on E175's held reads): one one-fly unit per
    HOLD_MISS_PER of relative miss of every condition whose rate misses its target by more than HOLD_TOL."""
    from experiments import E136_stage_population_fit as F
    pen = 0.0
    for r in rows:
        for c in ('on', 'off'):
            t, x = float(r[f'frac_{c}_target']), float(r[f'rate_{c}'])
            miss = abs(x - t) / t if t > 0 else np.inf
            if miss > F.HOLD_TOL:
                pen += miss / F.HOLD_MISS_PER
    return float(pen)


# ---------------------------------------------------------------------------
# step 0 and the record

def record_of(log=print) -> dict:
    """The record the entry quotes, from the saved scores (no simulation): the fitted model's megamat stage error on T
    against half b at the flies' pulses (E198's step0.json record, from E181's score) and the flies' (E181's step0.json),
    E198's bar at 3 s (its score.json part B), each against the entry's number."""
    d198, d181 = _results(E198_RESULTS), _results(E181_RESULTS)
    fresh(d198, d181)
    s198 = _read_json(d198 / 'score.json')
    st198 = _read_json(d198 / 'step0.json')
    st181 = _read_json(d181 / 'step0.json')
    bar3 = ((s198.get('part_b') or {}).get('bar') or {})
    fitted = ((st198.get('record') or {}).get('values') or {}).get('fitted')
    flies = ((st181.get('flies') or {}).get('stage'))
    vals = dict(bar_3s=bar3.get('bar') if bar3.get('readable') else None, fitted=fitted, flies=flies)
    quoted = dict(bar_3s=BAR_3S_QUOTED, fitted=FITTED_QUOTED, flies=FLIES_QUOTED)
    checks = {k: dict(entry=quoted[k], saved=v, ok=bool(v is not None and abs(float(v) - quoted[k]) <= QUOTED_TOL))
              for k, v in vals.items()}
    for k, c in checks.items():
        if not c['ok']:
            log(f"{LABEL} record: the entry's {k} {c['entry']} differs from the saved {c['saved']}")
    files = {f'e198 {n}': dict(path=str(d198 / n), sha256=_sha256_file(d198 / n)) for n in ('score.json', 'step0.json')
             if (d198 / n).exists()}
    files.update({f'e181 {n}': dict(path=str(d181 / n), sha256=_sha256_file(d181 / n)) for n in ('step0.json',)
                  if (d181 / n).exists()})
    return _js(dict(values=vals, checks=checks, ok=all(c['ok'] for c in checks.values()), files=files))


def a1_values_from(cs: Optional[pd.DataFrame], pc: Optional[pd.DataFrame]) -> Dict[str, Dict[str, Optional[float]]]:
    """Amendment a1's values read again from E201's tables (pure), per setting of STEP0_SETTINGS (None where a row is
    missing or not unique): from class_shares.csv at the kind of record (e139@0.030) the shares of 'megamat only', of
    'holds' (0 where absent) and of "megamat only or a worse class" (A1_WORSE_CLASSES summed); from panel_costs.csv the
    control mixtures' share worse than the family's beyond the spread on strength (A1_CMIX)."""
    kind = str(AMENDMENT_A1['values']['kind'])
    out: Dict[str, Dict[str, Optional[float]]] = {k: {} for k in ('megamat_only', 'holds', 'megamat_only_or_worse',
                                                                  'control_mixtures_worse')}
    for key, arm in STEP0_SETTINGS.items():
        name = f'{arm}@flies'
        sh = None
        if cs is not None and len(cs) and {'setting', 'kind', 'shares'} <= set(cs.columns):
            x = cs[(cs['setting'].astype(str) == name) & (cs['kind'].astype(str) == kind)]
            if len(x) == 1:
                v = x.iloc[0]['shares']
                sh = json.loads(v) if isinstance(v, str) else dict(v)
        out['megamat_only'][key] = None if sh is None else float(sh.get(MEGAMAT_ONLY, 0.0))
        out['holds'][key] = None if sh is None else float(sh.get('holds', 0.0))
        out['megamat_only_or_worse'][key] = None if sh is None else float(
            sum(float(sh.get(c, 0.0)) for c in A1_WORSE_CLASSES))
        cm = None
        need = {'setting', 'panel', 'view', 'against', A1_CMIX['column']}
        if pc is not None and len(pc) and need <= set(pc.columns):
            y = pc[(pc['setting'].astype(str) == name) & (pc['panel'].astype(str) == A1_CMIX['panel'])
                   & (pc['view'].astype(str) == A1_CMIX['view']) & (pc['against'].astype(str) == A1_CMIX['against'])]
            if len(y) == 1:
                cm = float(y.iloc[0][A1_CMIX['column']])
        out['control_mixtures_worse'][key] = cm
    return out


def a1_values(d: Path) -> Dict[str, Dict[str, Optional[float]]]:
    """`a1_values_from` on E201's class_shares.csv and panel_costs.csv in `d` (missing files give None values)."""
    fresh(d)
    cs = pd.read_csv(d / 'class_shares.csv') if (d / 'class_shares.csv').exists() else None
    pc = pd.read_csv(d / 'panel_costs.csv') if (d / 'panel_costs.csv').exists() else None
    return a1_values_from(cs, pc)


def a1_compare(read: Mapping, a1: Mapping) -> Tuple[bool, List[dict]]:
    """Whether the values read again agree with a1's within its tolerance (pure): (agree, the values that differ or are
    missing)."""
    v = a1['values']
    tol = float(v['tolerance'])
    diffs = []
    for name in ('megamat_only', 'holds', 'megamat_only_or_worse', 'control_mixtures_worse'):
        for key, want in v[name].items():
            got = (read.get(name) or {}).get(key)
            if got is None or not np.isfinite(float(got)) or abs(float(got) - float(want)) > tol:
                diffs.append(dict(value=name, setting=key, a1=float(want), read=got))
    return not diffs, diffs


def step0_verdict(open_as_locked: Optional[bool], why_as_locked: str, a1: Optional[Mapping],
                  read: Optional[Mapping]) -> Tuple[Optional[bool], str, Optional[dict]]:
    """Step 0's verdict with amendment a1 (pure; the note's part 2, "What step 0's record should say"): (open, why, the
    a1 record for step0.json). Without a1 in the lock the locked verdict stands. With it:
    - the locked rule waits (None: a share missing, or a wait of the coded reading): 'open' stays None, a1 not applied;
    - the locked rule closes step 0 (False: E200 has reported (b), or all three shares stand): 'open' False with the
      lock's own why, a1 beside;
    - a value read again differs from a1's by more than its tolerance: 'open' None, a1 not applied, step 0 waits for
      planning;
    - otherwise a1's verdict: 'open' False, why A1_WHY ("(z) under amendment a1 ...", the locked verdict beside)."""
    if a1 is None:
        return open_as_locked, why_as_locked, None
    agree, diffs = a1_compare(read or {}, a1)
    info = dict(values=_js(read or {}), values_agree=agree, differs=diffs, tolerance=a1['values']['tolerance'],
                verdict=dict(a1['verdict']), verdict_as_locked=dict(a1['verdict_as_locked']), note=dict(a1['note']),
                applied=False)
    if open_as_locked is None:
        info['not_applied'] = 'the locked rule waits: a1 is not applied'
        return None, why_as_locked, info
    if open_as_locked is False:
        info['not_applied'] = "the locked rule closes step 0 itself: its verdict is the lock's own, a1 beside"
        return False, why_as_locked, info
    if not agree:
        info['not_applied'] = "a value differs from a1's: a1's verdict is not applied"
        return None, (f"a value read again from E201's files differs from amendment a1's by more than "
                      f"{a1['values']['tolerance']} ({diffs[:4]}): a1's verdict is not applied; step 0 waits for "
                      "planning. As locked: " + str(why_as_locked)), info
    info['applied'] = True
    return False, A1_WHY, info


def part_step0(fallback: bool = False, log=print) -> dict:
    """Step 0 (no simulation, under the committed lock): E201's shares for the three settings at 3141 (`e201_shares`;
    with `fallback`, E201's reader run here first, `run_e201_reader`, while E201's own score is not out), E200's outcome
    (`e200_reported_b`), the stop rule (`step0_rule`); step0.json and step0_shares.csv. E201's letter must agree with
    the rule ((a): all three firm, the fit not made; (b): made), or step 0 waits for planning ('open' None). Without
    E201's score, step 0 waits ('open' None). Under amendment a1 (`step0_verdict`): 'rule' keeps the locked rule's
    own return, 'open_as_locked' and 'why_as_locked' the locked verdict, 'amendment' 'a1' and 'a1' its values read
    again from E201's files and compared, and 'open' and 'why' the verdict with a1."""
    lock = require_lock()
    e201 = e201_shares()
    if fallback and e201.get('status') == 'not out':
        e201 = run_e201_reader(log)
    e200 = e200_reported_b()
    shares = {k: (e201.get('shares') or {}).get(k, {}).get('share') for k in STEP0_SETTINGS}
    rule = step0_rule(shares, e200.get('b'))
    agrees = None
    if rule['open'] is not None and not e200.get('b') and e201.get('letter') in ('a', 'b'):
        agrees = bool((e201['letter'] == 'a') == (rule['open'] is False))
    open_l, why_l = rule['open'], rule['why']
    if agrees is False:
        open_l, why_l = None, (f"the shares' rule ({rule['why']}) and E201's letter ({e201.get('letter')}) disagree: "
                               "step 0 waits for planning")
    if not e200.get('readable', True):
        open_l, why_l = None, (f"E200's {e200.get('file')} is written and its letter is not found: step 0 waits for "
                               "planning")
    if e201.get('letter') == 'z' and not e200.get('b'):
        open_l, why_l = None, "E201's identity fails ((z)): no shares; step 0 waits for planning"
    a1 = lock.get('amendment_a1')
    read = a1_values(Path(e201['source']) if e201.get('source') else e201_dir())
    open_, why, a1_rec = step0_verdict(open_l, why_l, a1, read)
    rec = _js(dict(experiment=EXPERIMENT, lock_sha256=lock['sha256'], time=_now(), host=_host(), **_commits(),
                   settings=STEP0_SETTINGS, firm=FIRM_SHARE, bar=STEP0_BAR, shares=shares, e201=e201, e200=e200,
                   rule=rule, open_as_locked=open_l, why_as_locked=why_l, amendment='a1' if a1 else None, a1=a1_rec,
                   open=open_, why=why, e201_letter_agrees=agrees))
    _write_json(out_dir() / 'step0.json', rec)
    rows = [dict(key=k, setting=f'{a}@flies', share_megamat_only=shares[k], firm=FIRM_SHARE,
                 under=None if shares[k] is None else bool(shares[k] < FIRM_SHARE),
                 **{c: (e201.get('shares') or {}).get(k, {}).get(c) for c in ('kind', 'cls_scored', 'read_as',
                                                                             'stands', 'at_threshold')},
                 share_holds=read['holds'].get(k), share_megamat_only_or_worse=read['megamat_only_or_worse'].get(k),
                 share_cmix_worse=read['control_mixtures_worse'].get(k), open_as_locked=open_l, open=open_)
            for k, a in STEP0_SETTINGS.items()]
    _write_csv(pd.DataFrame(rows), 'step0_shares.csv')
    log(f"{LABEL} step 0: open {rec['open']} ({rec['why']}); as locked {open_l}; shares {shares}; E201 "
        f"{e201.get('status')} ({e201.get('letter')}); E200 {e200.get('first')}")
    return rec


def step0_state() -> dict:
    """step0.json as written ({'open': None} before)."""
    fresh(out_dir())
    return _read_json(out_dir() / 'step0.json') or dict(open=None, why='step 0 not made')


# ---------------------------------------------------------------------------
# reading a row (E181's `read`, on a point)

def ctx_of(lock: Mapping, digest: str) -> 'P.Ctx':
    return P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label=LABEL,
                 code_digest=str(digest))


def row_ready(row: Mapping, lock: Mapping, digest: Optional[str] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: step I's rows are made by --part identity; any other once step 0
    opens the fit, step I is exact under the lock for the running code, and the row's point is written."""
    wave = str(row.get('wave', ''))
    if wave == 'I':
        return False, 'step I is made by --part identity'
    if wave not in LANE_WAVES:
        return False, f"wave {wave!r} is not a lane's"
    s0 = step0_state()
    if s0.get('open') is not True:
        return False, f"step 0 does not open the fit ({s0.get('why')})"
    st = identity_state(lock, digest)
    if st != 'exact':
        return False, f'step I is {st}'
    if load_point(str(row['point'])) is None:
        return False, f"its point {row['point']} is not written"
    return True, ''


def _line(tag: str, out: Mapping) -> str:
    bound = ' (at a bound)' if P._truthy(out.get('at_bound_thr')) or P._truthy(out.get('at_bound_apl')) else ''
    return (f"{LABEL} {tag}: {float(out['seconds']):.0f} s, peak {out['peak_rss_gb']} GB, rate on "
            f"{float(out['rate_on']):.4f} / off {float(out['rate_off']):.4f}, hold x{float(out['thr_factor']):.4g} / "
            f"x{float(out['apl_factor']):.4g} in {int(out['hold_n_sims'])} simulations{bound}"
            f"{', the hold fails' if hold_fails(out) else ''}, largest counts {out.get('max_count_on')} / "
            f"{out.get('max_count_off')}, late share {out.get('late_share_on')}, {_now()}")


def simulate_row(row: Mapping, label: str = LABEL) -> Tuple['P.ReadPt', 'P.Arm', Dict[str, float], dict]:
    """A listed row read without claiming or saving: its point (points/), E175's Arm of it (`make_arm`), its four
    coordinates, and E175's `simulate_read` at the row's pulse (`pulse_kws`). Returns (the read point, the arm, z, rr)."""
    point = load_point(str(row['point']))
    if point is None:
        raise RuntimeError(f"{row['tag']}: its point {row['point']} is not written")
    name, pulse = point_of_arm(str(row['arm']))
    if name != str(row['point']) or read_pulse(str(row['panel']), pulse) != float(row['pulse']):
        raise ValueError(f"{row['tag']}: its arm, point and pulse disagree")
    arm = make_arm(str(row['arm']), point)
    z = point_z4(point)
    pt = P.ReadPt(str(row['arm']), str(row['panel']), str(row['wiring']))
    rr = P.simulate_read(arm, pt.panel, pt.wiring, z, label=label, **pulse_kws(pulse))
    return pt, arm, z, rr


def read(row: Mapping, lane: str, lock: Mapping, ctx: 'P.Ctx', reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One listed read, refused unless ready (`row_ready`), claimed by mkdir of results/.../claims/<tag>/ (E134's
    `claim`; None if done or claimed elsewhere; released on failure): `simulate_row`, then E175's `save_read` (the
    spike times, E134's step-3 layout with every window, <tag>_run.json last, in each of ctx.dirs; its row in
    reads_<host>_<lane>.csv; its provenance, H.model_provenance, in provenance_read_<host>_<lane>.json)."""
    from experiments import E134_population_baseline as B
    from experiments import E177_bouton_depletion_pulses as D
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock, ctx.code_digest)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{LABEL} {tag}: claimed by another process, skipped')
        return None
    try:
        D.check_memory()
        pt, arm, z, rr = simulate_row(row, label=f'{LABEL} {tag}')
        out = P.save_read(pt, arm, z, rr, lane, ctx)
        log(_line(tag, out))
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=ctx.root)
        raise


def _memory_exit(lane: str, after: str, max_rss_gb: Optional[float], log=print) -> None:
    if max_rss_gb and rss_gb() > float(max_rss_gb):
        log(f'{LABEL} {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {after}: exit {EXIT_RESTART} to be '
            'restarted')
        sys.exit(EXIT_RESTART)


def drivers_running() -> List[str]:
    """The runs whose driver is running: its state file says not done and its heartbeat is younger than STALE_MIN."""
    out = []
    for run in FIT_RUNS:
        s = _read_json(state_path(run))
        if s and not s.get('done') and (time.time() - float(s.get('heartbeat', 0))) < STALE_MIN * 60:
            out.append(run)
    return out


def lane_start(lane: str, log=print) -> Tuple[dict, dict]:
    """A lane's or a driver's start: the committed lock and the code state (`lane_code_state`), refused where step I
    failed ((z)) or differs (an error of the path). Returns (lock, state)."""
    lock = require_lock()
    state = lane_code_state()
    st = identity_state(lock, state['digest'])
    if st == 'failed':
        raise RuntimeError(f"{LABEL}'s step I failed (outcome (z)); no read runs")
    if st == 'differs':
        raise RuntimeError(f"{LABEL}'s step I differs beyond its gate (an error of the path, not (z)); no read runs")
    return lock, state


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              wait: bool = False, pulses: Optional[Sequence[float]] = None, log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `waves`, default every lane's, and only the
    rows at `pulses` where given: hal's lanes take the half-second reads, 0.5), by claims,
    skipping what is done, claimed elsewhere or not ready, under the committed lock and step I exact for the code the
    lane runs. The list is read again before each read. With nothing ready the lane ends, or with `wait`, while a
    driver runs (`drivers_running`), polls every POLL_S for its next call. After a read, once the memory passes
    `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock, state = lane_start(lane, log)
    if identity_state(lock, state['digest']) != 'exact':
        log(f"{LABEL} lane {lane}: step I is not recorded exact under this lock for the code state "
            f"{str(state['digest'])[:12]}; no read runs yet")
        return 0
    ctx = ctx_of(lock, state['digest'])
    waves = list(waves or LANE_WAVES)
    n, tried, said = 0, set(), ''
    while True:
        rl = read_list().sort_values('order')
        check_listed(rl, lock)
        rl = rl[rl['wave'].isin(waves)]
        if pulses:
            rl = rl[rl['pulse'].astype(float).isin([float(x) for x in pulses])]
        rt = reads_table()
        done = set(rt['tag'].astype(str)) if len(rt) else set()
        cdir = out_dir() / 'claims'
        fresh(cdir)
        claimed = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried
                and str(r['tag']) not in claimed]
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock, state['digest'])[0]]
        if not todo:
            running = drivers_running() if wait else []
            if running:
                msg = f'{LABEL} lane {lane}: waiting for the {"/".join(running)} driver\'s next call'
                if msg != said:
                    log(f'{msg}, {_now()}')
                    said = msg
                time.sleep(POLL_S)
                continue
            if rows:
                log(f'{LABEL} lane {lane}: {len(rows)} listed reads not ready here '
                    f'({row_ready(rows[0], lock, state["digest"])[1]})')
            break
        said = ''
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, ctx, reclaim, done, log)
        if out is None:
            continue
        n += 1
        _memory_exit(f'lane {lane}', str(row['tag']), max_rss_gb, log)
    log(f'{LABEL} lane {lane}: {n} reads made, {_now()}')
    return n


# ---------------------------------------------------------------------------
# scoring a call (no simulation)

def variant_name(arm: str) -> str:
    """The name an arm's reads are registered under with E136's score functions: 'E202:<arm>@record'."""
    return f'{LABEL}:{arm}@{P.RECORD}'


def load_run(tag: str):
    """A saved read by its tag (E175's `load_read_run` without the other windows, so that its stages are the windows
    of record), from this experiment's folders; None if absent."""
    dirs = read_dirs()
    fresh(*[d for d in dirs if Path(d).exists()])
    return P.load_read_run(tag, dirs=dirs, windows=False)


def tag_for(arm: str, panel: str, wiring: str, best: Optional[Mapping[str, str]] = None) -> str:
    """The tag a registered arm reads at (panel, wiring): a run's point ('fitpt', 'twinpt-p05') on megamat on the fit's
    wirings at the run's own pulse is its best call's read (`best`: point name -> the best call's arm), every other
    read its own."""
    point, pulse = point_of_arm(arm)
    best = best or {}
    for run, d in FIT_RUNS.items():
        if point == d['point'] and pulse == d['pulse'] and panel == PANEL and wiring in FIT_WIRINGS and point in best:
            return tag_of(best[point], panel, wiring)
    return tag_of(arm, panel, wiring)


def register(F, arms: Sequence[str], best: Optional[Mapping[str, str]] = None) -> Dict[str, str]:
    """Registers arms with E136's score functions (their loaders read `tag_for`'s runs). Returns {arm: name}."""
    out = {}
    for a in arms:
        name = variant_name(a)
        F.register_variant(name, (lambda pt, claw_after=False, a=a: load_run(tag_for(a, pt.panel, pt.wiring, best))))
        out[a] = name
    return out


def call_values(rows: Sequence[Mapping], sc: Mapping[str, float], stages: Sequence[str]) -> dict:
    """A call's loss and readings from its two reads' rows and E136's StageLoss dict on them against half a (pure):
    the loss ('loss_stages', the wirings' mean views' stage error, E136's; 'hold_penalty'; 'loss' their sum), each
    wiring's stage error and their mean (beside), each stage's error, the rates and, per wiring, the hold and the
    realism readings (the largest counts, the late share)."""
    pen = hold_penalty(rows)
    out = dict(loss_stages=float(sc['stage_error']), hold_penalty=pen, loss=float(sc['stage_error']) + pen,
               stage_error_mean_wirings=float(np.mean([float(sc[f'stage_error_{w}']) for w in FIT_WIRINGS])),
               stage_error_downstream=float(sc.get('stage_error_downstream', np.nan)))
    out.update({f'stage_error_{w}': float(sc[f'stage_error_{w}']) for w in FIT_WIRINGS})
    out.update({f'{s}_error': float(sc[f'{s}_error']) for s in stages})
    out.update({f'{s}_error_{w}': float(sc[f'{s}_error_{w}']) for s in stages for w in FIT_WIRINGS})
    reads = {}
    keys = ('rate_on', 'rate_off', 'frac_on_target', 'frac_off_target', 'thr_factor', 'apl_factor', 'at_bound_thr',
            'at_bound_apl', 'max_count_on', 'max_count_off', 'p99_count_resp_on', 'p99_count_resp_off',
            'late_share_on', 'late_share_off', 'after_pulse_share_on', 'after_pulse_share_off', 'max_late_count_on',
            'max_late_count_off', 'n_count_10plus_on', 'n_count_10plus_off', 'bouton_ves_p', 'pn_inhadd', 'pn_inhsc',
            'seconds', 'peak_rss_gb', 'host', 'lane', 'code_digest')
    for r in rows:
        reads[str(r['wiring'])] = {k: r.get(k) for k in keys if k in r}
        reads[str(r['wiring'])]['hold_fails'] = hold_fails(r)
    out['reads'] = reads
    out['max_count_on'] = max(float(r.get('max_count_on', np.nan)) for r in rows)
    out['max_count_off'] = max(float(r.get('max_count_off', np.nan)) for r in rows)
    out['late_share_on'] = float(np.mean([float(r.get('late_share_on', np.nan)) for r in rows]))
    out['late_share_off'] = float(np.mean([float(r.get('late_share_off', np.nan)) for r in rows]))
    return out


def score_call(arm: str, log=print) -> dict:
    """A call scored from its two saved reads (no simulation): E136's `score_megamat` of the registered arm on real
    and M1 against half a on the measure in force (strength by odor, E139's), `call_values` with the reads' rows."""
    rt = reads_table()
    tags = [tag_of(arm, PANEL, w) for w in FIT_WIRINGS]
    rows = [rt[rt['tag'].astype(str) == t].iloc[-1].to_dict() for t in tags]
    with P.e136() as F:
        stages = tuple(F.LOSS_STAGES)
        names = register(F, [arm])
        try:
            sc = F.score_megamat(names[arm], stages, FIT_HALF, FIT_WIRINGS)
        finally:
            F.VARIANT_LOADERS.pop(names[arm], None)
    if sc is None:
        raise RuntimeError(f'{arm}: a run of the call is not found in {read_dirs()}')
    return call_values(rows, sc, stages)


def check_stages(log=print) -> Tuple[str, ...]:
    """The stages the loss reads: E136's stage classes on the measure in force must find all four readable (E198's
    `part_score`'s check)."""
    with P.e136() as F:
        F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable')
        return tuple(F.LOSS_STAGES)


# ---------------------------------------------------------------------------
# the driver

def _heartbeat(run: str, **k) -> None:
    s = _read_json(state_path(run))
    s.update(run=run, host=_host(), pid=os.getpid(), time=_now(), heartbeat=time.time(), **k)
    _write_json(state_path(run), s)


def driver_claim(run: str, lane: str, reclaim: bool = False) -> bool:
    """The run's driver claim (E134's `claim` of 'driver-<run>'): one driver at a time; a claim of this host whose
    process is gone is taken back."""
    from experiments import E134_population_baseline as B
    tag = f'driver-{run}'
    if B.claim(tag, lane, reclaim, root=out_dir()):
        return True
    c = _read_json(out_dir() / 'claims' / tag / 'claim.json')
    if c.get('host') == _host():
        try:
            os.kill(int(c.get('pid', -1)), 0)
        except (ProcessLookupError, ValueError):
            return B.claim(tag, lane, True, root=out_dir())
        except PermissionError:
            return False
    return False


def gate_open(run: str) -> Tuple[bool, str]:
    """Whether a run's driver may run: the fit once step 0 opens it; the twin only on a fall at 3 s (the score's
    gates, `gates_of`)."""
    s0 = step0_state()
    if s0.get('open') is not True:
        return False, f"step 0 does not open the fit ({s0.get('why')})"
    if run == 'twin':
        g = (_read_json(out_dir() / 'score.json').get('gates') or {})
        if g.get('W') is not True:
            return False, f"the twin is gated on a fall at 3 s (gate {g.get('W')})"
    return True, ''


def part_fit(lane: Optional[str] = None, twin: bool = False, reclaim: bool = False,
             max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, reverse: bool = False, log=print) -> dict:
    """The fit's driver (`--twin`: the twin's): under the committed lock, step 0 open (`gate_open`), step I exact for
    the code it runs, the run's driver claim. E136's search (`search`) from `start_point` with `first_steps`; each new
    point k is written to points/ and calls_<run>.json, its two rows listed (wave 'F' or 'W'), and the driver waits
    for both rows (reading them itself as lane `lane` where given: real first, M1 first with `reverse`), scores the call
    (`score_call`) and records it. A recorded call is replayed without reading (`CallRecord.expect`). Before listing
    the fit's first call, E200's outcome is read again: (b) stops it. At the end the run's state is 'done' with its best
    point, and its point's wave ('P' or 'X') is listed (`part_release`). The process exits with EXIT_RESTART when its
    memory passes `max_rss_gb` after a read; the replay takes it up again."""
    from experiments import E134_population_baseline as B
    run = 'twin' if twin else 'fit'
    d = FIT_RUNS[run]
    ok, why = gate_open(run)
    if not ok:
        raise RuntimeError(f'{LABEL} {run}: {why}')
    lock, state = lane_start(lane or f'{_host()}-driver', log)
    if identity_state(lock, state['digest']) != 'exact':
        raise RuntimeError(f"{LABEL} {run}: step I is not exact for the code state {str(state['digest'])[:12]}")
    if not driver_claim(run, lane or 'driver', reclaim):
        raise RuntimeError(f"{LABEL} {run}: another driver holds claims/driver-{run} (--reclaim to take it over)")
    stages = check_stages(log)
    ctx = ctx_of(lock, state['digest'])
    rec = CallRecord(calls_path(run), run)
    rec.rec.update(lock_sha256=lock['sha256'], start=lock['fit']['start'], steps=lock['fit']['first_steps'],
                   coords=list(COORDS), pulse=d['pulse'], max_calls=MAX_CALLS, stages=list(stages))
    rec.save()
    t0 = time.time()

    def wait_read_score(k: int, arm: str) -> float:
        tags = [tag_of(arm, PANEL, w) for w in FIT_WIRINGS]
        order = tags[::-1] if reverse else tags
        said = False
        while True:
            rt = reads_table()
            have = set(rt['tag'].astype(str)) if len(rt) else set()
            if all(t in have for t in tags):
                break
            if lane:
                rl = read_list()
                for t in order:
                    if t in have:
                        continue
                    row = rl[rl['tag'] == t].iloc[0].to_dict()
                    out = read(row, lane, lock, ctx, False, have, log)
                    if out is not None:
                        _memory_exit(f'driver {run} ({lane})', t, max_rss_gb, log)
                        break
                else:
                    if not said:
                        log(f'{LABEL} {run} call {k}: waiting for {[t for t in tags if t not in have]}, {_now()}')
                        said = True
                    _heartbeat(run, waiting=[t for t in tags if t not in have], k=k, done=False)
                    time.sleep(POLL_S)
                continue
            if not said:
                log(f'{LABEL} {run} call {k}: waiting for {[t for t in tags if t not in have]}, {_now()}')
                said = True
            _heartbeat(run, waiting=[t for t in tags if t not in have], k=k, done=False)
            time.sleep(POLL_S)
        v = score_call(arm, log)
        r = rec.score(k, v)
        log(f"{LABEL} {run} call {k} ({arm}): loss {r['loss']:.4f} (stages {r['loss_stages']:.4f}, holds "
            f"{r['hold_penalty']:.3f}; real {r['stage_error_real']:.4f}, M1 {r['stage_error_M1']:.4f}), release "
            f"probability {dep_of(r['z']):.4g}, largest counts {r['max_count_on']:.0f} / {r['max_count_off']:.0f}, "
            f"late share {r['late_share_on']:.3f}, {_now()}")
        return float(r['loss'])

    def evaluate(k: int, zc: Tuple[float, ...], phase: str, call: int) -> float:
        r = rec.expect(k, zc, phase)
        arm = arm_of(call_point(k, run), d['pulse'])
        if r is not None and r['state'] == 'scored':
            return float(r['loss'])
        z = dict(zip(COORDS, zc))
        if r is None and run == 'fit' and k == 0:
            e200 = e200_reported_b()
            if e200.get('b') or not e200.get('readable', True):
                raise RuntimeError(f"{LABEL} fit: E200 has reported its outcome (b) before the first call; the fit "
                                   "is not made")
        # each step is idempotent, so a driver stopped between them takes the call up where it stopped
        write_point(make_point(call_point(k, run), z, run=run, k=k, phase=phase, call=call))
        if r is None:
            rec.add(k, zc, phase, call, call_point(k, run))
        append_reads(call_rows(k, run))
        if r is None:
            log(f"{LABEL} {run} call {k} listed ({phase}, search call {call}): "
                f"{', '.join(f'{c} {v:.5g}' for c, v in z.items())}, release probability {dep_of(z):.4g}, {_now()}")
        _heartbeat(run, k=k, done=False)
        return wait_read_score(k, arm)

    lk = lock['fit']
    x0 = np.array([float(lk['start'][c]) for c in COORDS], dtype=float)
    steps = np.array([float(lk['first_steps'][c]) for c in COORDS], dtype=float)
    try:
        res = search(evaluate, x0, steps, int(lk['max_calls']))
    finally:
        # a driver that stops (an error, or EXIT_RESTART) lets the next one replay the record
        B.release(f'driver-{run}', root=out_dir())
    best = res['best']
    out = dict(run=run, n_calls=res['n_calls'], n_points=res['n_points'], restarted=res['restarted'],
               restart_from=res['restart_from'], messages=res['messages'], calls_left=res['calls_left'],
               best_k=int(best['k']), best_point=call_point(int(best['k']), run), best_loss=float(best['loss']),
               best_z=dict(zip(COORDS, best['z'])), best_p=dep_of(dict(zip(COORDS, best['z']))),
               at_bound=at_bound(best['z']), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               **_commits())
    rec.rec['result'] = _js(out)
    rec.save()
    _heartbeat(run, done=True, result=out)
    log(f"{LABEL} {run}: done, {res['n_calls']} calls, {res['n_points']} points, best call {best['k']} loss "
        f"{best['loss']:.4f}{', restarted from call ' + str(res['restart_from']) if res['restarted'] else ''}")
    part_release('P' if run == 'fit' else 'X', score=False, log=log)
    return out


def run_result(run: str) -> dict:
    """A run's result as its driver recorded it ({} before it is done)."""
    fresh(out_dir())
    return (_read_json(calls_path(run)).get('result') or {})


# ---------------------------------------------------------------------------
# the score (no simulation)

def best_arms() -> Dict[str, str]:
    """Each done run's point name -> its best call's arm ('fitpt' -> 'fitp<k>', 'twinpt' -> 'twinp<k>-p05')."""
    out = {}
    for run, d in FIT_RUNS.items():
        r = run_result(run)
        if r:
            out[d['point']] = arm_of(call_point(int(r['best_k']), run), d['pulse'])
    return out


def calls_table(run: str) -> pd.DataFrame:
    """A run's calls as a table (score_calls_<run>.csv): per call its point, coordinates, factors, release probability,
    run, search call, loss and its parts, and the realism readings."""
    rec = _read_json(calls_path(run))
    rows = []
    for r in rec.get('points') or []:
        x = {k: v for k, v in r.items() if k not in ('reads', 'z', 'z_clipped')}
        x.update({f'z_{c}': v for c, v in (r.get('z') or {}).items()})
        x.update({f'factor_{c}': float(np.exp(v)) for c, v in (r.get('z') or {}).items() if c != 'dep'})
        if 'dep' in (r.get('z') or {}):
            x['release_probability'] = dep_of(r['z'])
        for w, rd in (r.get('reads') or {}).items():
            x.update({f'{k}_{w}': v for k, v in rd.items()})
        rows.append(x)
    return pd.DataFrame(rows)


def t_change(S: Mapping, name: str, ref: str, half: str = 'held') -> Optional[float]:
    """Megamat's stage error's change from a reference, T's mean against a half (pure on `pulse_values`' halves)."""
    hv = ((S.get('halves') or {}).get(name) or {}).get(half) or {}
    rv = ((S.get('halves') or {}).get(ref) or {}).get(half) or {}
    a = E181._t_mean(hv.get('values') or {}, 'stage', T_WIRINGS)
    b = E181._t_mean(rv.get('values') or {}, 'stage', T_WIRINGS)
    return None if a is None or b is None else float(a - b)


def t_value(S: Mapping, name: str, half: str = 'held') -> Optional[float]:
    hv = ((S.get('halves') or {}).get(name) or {}).get(half) or {}
    return E181._t_mean(hv.get('values') or {}, 'stage', T_WIRINGS)


def apl16_rows_of(F, name: str, log=print) -> pd.DataFrame:
    """Every APL16 read of a registered arm (E136's `apl16_rows`: E67's `full_row`, the APL-effect statistics, the four
    bands with the flag and the largest counts), with E139's calibrated `apl_effect_parts` (prefixed cal_), as E198's
    `apl16_effect_rows`; a 'Realism flag:' line for every flagged read."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E198_pulse_bar_panels as E198
    rows = F.apl16_rows(name)
    if not len(rows):
        return rows
    rows = rows.copy()
    cal = []
    for r in rows.itertuples():
        run = F.load_read(F.ReadPoint(name, APL16, str(r.wiring), None))
        try:
            cal.append({f'cal_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(run)).items()})
        except Exception as e:      # a reading beside; the row says what it could not read
            cal.append(dict(cal_failed=f'{type(e).__name__}: {e}'[:300]))
        del run
    rows = pd.concat([rows.reset_index(drop=True), pd.DataFrame(cal)], axis=1)
    rows['concentrations'] = H.APPROX_CONC_NOTE
    for r in rows.to_dict('records'):
        if E198.is_flag(r.get('realism_flag')):
            log(f"Realism flag: {LABEL} {name} on the APL16 input, {r['wiring']}: {r['realism_flag']}")
    return rows


START_CHECK_TOL = 1e-9


def start_check(F, stages: Sequence[str], log=print) -> dict:
    """A reading beside (gating nothing): the fit's first call (its start, the fitted model with the depletion at
    0.01) against E177's saved reads at the same point (E177's 'fitted-dep0.01' on real and M1 at the flies' pulses),
    megamat's stage error against half a over the two, as the loss reads it; 'equal' within START_CHECK_TOL."""
    from experiments import E177_bouton_depletion_pulses as D
    rec = _read_json(calls_path('fit'))
    pts = rec.get('points') or []
    if not pts or pts[0].get('state') != 'scored':
        return dict(status='not read')
    D.register(F, [E181.DEP_REF])
    sc = F.score_megamat(D.variant_name(E181.DEP_REF), stages, FIT_HALF, FIT_WIRINGS)
    if sc is None:
        return dict(status="E177's runs not found")
    a, b = float(pts[0]['loss_stages']), float(sc['stage_error'])
    out = dict(status='read', call0=a, e177=b, diff=a - b, equal=bool(abs(a - b) <= START_CHECK_TOL),
               words="the fit's first call against E177's fitted-dep0.01 on real and M1 (beside; gates nothing)")
    if not out['equal']:
        log(f"{LABEL} start check: the first call's stage error {a:.12g} differs from E177's {b:.12g} at the same "
            "point (beside; name it)")
    return out


def wave_done(wave: str, have: set) -> bool:
    """Whether every planned row of a wave is read (`have`: the done tags)."""
    return all(r['tag'] in have for r in planned_rows() if r['wave'] == wave)


def part_score(log=print) -> dict:
    """The score (no simulation): step 0's record; step I's state for every code digest among the reads; each run's
    calls (score_calls_<run>.csv) and result; step 2: the point on T at 3 s against both halves and its change from
    the fitted model at the flies' pulses (`falls_of` with BAR and E198's bar at 3 s), at 0.5 s from E136's A1 beside;
    step 3: E181's class at the flies' pulses ("holds", `E181.gated_class`), what pays, the APL16 reads with the bands;
    step 3h's class at 0.5 s beside; the twin's point and "the pulse's only" (`pulse_only`); the outcome letters and the
    gates (`gates_of`). Writes score.json, score_calls_<run>.csv, score_megamat.csv, score_panels.csv,
    score_apl16.csv."""
    from experiments import E198_pulse_bar_panels as E198
    t0 = time.time()
    lock = require_lock(check_git=False)
    s0 = step0_state()
    rt = reads_table()
    have = set(rt['tag'].astype(str)) if len(rt) else set()
    digests = sorted(set(rt['code_digest'].dropna().astype(str))) if len(rt) and 'code_digest' in rt else []
    ident = {dg: identity_state(lock, dg) for dg in digests}
    ident_now = E198.combine_states(ident) if digests else 'missing'
    if not digests:
        try:
            ident_now = identity_state(lock)
        except Exception:      # no olfsysm build to read the digest from (the score's host); the reads' digests rule
            ident_now = 'missing'
    for run in FIT_RUNS:
        tab = calls_table(run)
        if len(tab):
            _write_csv(tab, f'score_calls_{run}.csv')
    results = {run: run_result(run) for run in FIT_RUNS}
    best = best_arms()
    bar3 = (lock.get('bars') or {}).get('bar_3s')
    out = dict(experiment=EXPERIMENT, time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits(),
               step0=dict(open=s0.get('open'), why=s0.get('why'), shares=s0.get('shares'),
                          open_as_locked=s0.get('open_as_locked'), amendment=s0.get('amendment')),
               identity=ident_now,
               identity_by_digest=ident, n_reads=len(have), runs=results, bars=dict(bar=BAR, bar_3s=bar3))
    if (_read_json(calls_path('fit')).get('points') or [{}])[0].get('state') == 'scored':
        with P.e136() as F:
            out['start_check'] = start_check(F, tuple(F.LOSS_STAGES), log)
    fall = dict(read=False)
    cls, flags, halves_disagree, holds = None, None, None, None
    mrows, prows, arows = [], [], []
    fit_done = bool(results.get('fit'))
    twin_done = bool(results.get('twin'))
    if fit_done and wave_done('P', have):
        with P.e136() as F:
            F.require_gate()
            stages = tuple(F.LOSS_STAGES)
            E181.register_references(F)
            arms = ['fitpt', 'fitpt-p05'] + (['twinpt', 'twinpt-p05'] if twin_done and wave_done('X', have) else [])
            names = register(F, arms, best)
            try:
                S = E181.pulse_values(F, 'flies', [], stages, log)
                S['arm_names'] = {}
                for a in arms:
                    if point_of_arm(a)[1] is None:
                        E198.arm_values(F, S, names[a], stages, log)
                Sh = E181.pulse_values(F, 'half', [], stages, log)
                Sh['arm_names'] = {}
                for a in arms:
                    if point_of_arm(a)[1] is not None:
                        E198.arm_values(F, Sh, names[a], stages, log)
                fitted, fam = S['refs'][E181.FITTED], S['refs'][E181.FAMILY]
                fitted_h = Sh['refs'][E181.FITTED]
                ch = {h: t_change(S, names['fitpt'], fitted, h) for h in ('held', 'fit', 'all')}
                ch_h = {h: t_change(Sh, names['fitpt-p05'], fitted_h, h) for h in ('held', 'fit', 'all')}
                fall = falls_of(ch['held'], BAR, bar3)
                fall_a = falls_of(ch['fit'], BAR, bar3)
                halves_disagree = bool(fall_a.get('falls') != fall.get('falls')) if fall_a.get('read') else None
                step2 = dict(change_3s=ch, change_05s=ch_h, fall=fall, fall_half_a=fall_a,
                             fall_05s=falls_of(ch_h['held'], BAR, None), halves_disagree=halves_disagree,
                             value_3s={h: t_value(S, names['fitpt'], h) for h in ('held', 'fit', 'all')},
                             fitted_3s={h: t_value(S, fitted, h) for h in ('held', 'fit', 'all')},
                             value_05s={h: t_value(Sh, names['fitpt-p05'], h) for h in ('held', 'fit', 'all')},
                             fitted_05s={h: t_value(Sh, fitted_h, h) for h in ('held', 'fit', 'all')},
                             family_3s={h: t_value(S, fam, h) for h in ('held', 'fit', 'all')})
                step2['fitted_check'] = dict(entry=FITTED_QUOTED, saved=step2['fitted_3s']['held'],
                                             ok=bool(step2['fitted_3s']['held'] is not None and abs(
                                                 step2['fitted_3s']['held'] - FITTED_QUOTED) <= QUOTED_TOL))
                out['step2'] = step2
                mrows += [dict(r, pulse_key='flies') for r in E181.megamat_rows('flies', S)]
                mrows += [dict(r, pulse_key='half') for r in E181.megamat_rows('half', Sh)]
                if wave_done('G', have):
                    cls = E181.gated_class(F, names['fitpt'], stages, S, 'flies')
                    a16 = apl16_rows_of(F, names['fitpt'], log)
                    flags = [f"{r['wiring']}: {r['realism_flag']}" for r in a16.to_dict('records')
                             if E198.is_flag(r.get('realism_flag'))] if len(a16) else []
                    holds = bool(cls.get('status') == 'read' and cls.get('cls') == 'holds')
                    out['step3'] = dict(cls=cls, holds=holds, pays=E181._pays(cls) if cls else [], flags=flags,
                                        spreads=S['spreads'], g_spreads=S['g_spreads'])
                    if len(a16):
                        arows.append(a16.assign(pulse_key='flies'))
                    p = (S.get('arm_rows') or {}).get(names['fitpt'], {}).get('panels')
                    if p is not None and len(p):
                        prows.append(p.assign(pulse_key='flies'))
                if wave_done('H', have):
                    cls_h = E181.gated_class(F, names['fitpt-p05'], stages, Sh, 'half')
                    a16h = apl16_rows_of(F, names['fitpt-p05'], log)
                    out['step3h'] = dict(cls=cls_h, words='a reading beside; chooses nothing')
                    if len(a16h):
                        arows.append(a16h.assign(pulse_key='half'))
                    p = (Sh.get('arm_rows') or {}).get(names['fitpt-p05'], {}).get('panels')
                    if p is not None and len(p):
                        prows.append(p.assign(pulse_key='half'))
                if 'twinpt' in names:
                    tw = t_change(S, names['twinpt'], fitted, 'held')
                    out['twin'] = dict(change_3s=tw, change_05s=t_change(Sh, names['twinpt-p05'], fitted_h, 'held'),
                                       fall_3s=falls_of(tw, BAR, bar3), pulse_only=pulse_only(ch['held'], tw, BAR))
            finally:
                for n in names.values():
                    F.VARIANT_LOADERS.pop(n, None)
    letters = outcome_letters(s0, ident_now, fall, cls, flags, halves_disagree)
    gates = gates_of(dict(fit_done=fit_done, fall=fall, holds=holds, twin_done=twin_done))
    out.update(letters=letters, gates=gates, realism_flags=letters['flagged'], concentrations=H.APPROX_CONC_NOTE,
               seconds=round(time.time() - t0, 1))
    if mrows:
        _write_csv(pd.DataFrame(mrows), 'score_megamat.csv')
    if prows:
        _write_csv(pd.concat(prows, ignore_index=True, sort=False), 'score_panels.csv')
    if arows:
        _write_csv(pd.concat(arows, ignore_index=True, sort=False), 'score_apl16.csv')
    _write_json(out_dir() / 'score.json', _js(E198._str_keys(out)))
    log(f"{LABEL} score: first letter {letters['first']} ({letters['why']}); (d) {letters['d']}, (e) {letters['e']}; "
        f"gates {gates}; {out['seconds']:.0f} s")
    return out


# ---------------------------------------------------------------------------
# releasing the gated waves

def wave_rows(wave: str) -> List[dict]:
    return [r for r in planned_rows() if r['wave'] == wave]


def part_release(wave: Optional[str] = None, score: bool = True, log=print) -> pd.DataFrame:
    """The gated waves whose gate the record opens, listed (`gates_of` on the score, made first unless not `score`):
    'P' once the fit is done (its best point written as 'fitpt'), 'G' on a fall, 'H' on a hold, 'X' once the twin is
    done (its best point written as 'twinpt'); only `wave` where given. The twin's calls ('W') are listed by its
    driver. Returns the list."""
    lock = require_lock(check_git=False)
    if score:
        part_score(log)
    sc = _read_json(out_dir() / 'score.json')
    g = dict(sc.get('gates') or {})
    for run, dd in FIT_RUNS.items():
        r = run_result(run)
        if r:
            g['P' if run == 'fit' else 'X'] = True if run == 'fit' or g.get('W') else g.get('X')
            z = r['best_z']
            write_point(make_point(dd['point'], z, run=run, best_k=int(r['best_k']), best_loss=r['best_loss'],
                                   words=f"the best call of {dd['words']}"))
    rl = read_list()
    for w in ([wave] if wave else list(GATED_WAVES)):
        if w not in GATED_WAVES:
            raise ValueError(f'{w}: not a gated wave')
        if g.get(w) is not True:
            log(f'{LABEL} release {w}: not open ({g.get(w)})')
            continue
        rl = append_reads(wave_rows(w))
        check_listed(rl, lock)
        log(f'{LABEL} release {w}: {len(wave_rows(w))} rows listed ({WAVES[w]["words"]})')
    return rl


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by wave and state."""
    rl = read_list()
    rt = reads_table()
    done = set(rt['tag'].astype(str)) if len(rt) else set()
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    if len(rl):
        log(rl.groupby(['wave', 'panel', 'state']).size().to_string())
        log(f'{len(rl)} rows listed (budget {budget_of(list(rl["wave"]))}); step 0 {step0_state().get("open")}; '
            f'drivers running {drivers_running()}')
    else:
        log(f'{LABEL}: no reads listed')
    return rl


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_COLUMNS: Tuple[str, ...] = tuple(P.VARIANT_COLUMNS) + ('z_dep', 'late_share_on', 'late_share_off',
                                                                'max_late_count_on', 'max_late_count_off')


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), the wave, the point and its call, the panel and wiring,
    and VARIANT_COLUMNS from the run's run.json (E175's `run_params`), the point's 'dep' coordinate and the tag's row
    in the reads. A run with no row in the reads or the plan is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    planned = {r['tag']: r for r in planned_rows()}
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index or tag not in planned:
            unread.append(tag)
            continue
        pt = P.parse_tag(tag)
        row, lr = reads.loc[tag], planned[tag]
        point = load_point(lr['point']) or {}
        frun = P.run_params(d)
        m = CALL_RE.match(lr['point'])
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=E181.FITTED, wave=lr['wave'], point=lr['point'],
                 call=int(m.group(2)) if m else None, fit=('twin' if lr['wave'] in TWIN_WAVES else 'fit'),
                 panel=pt.panel, wiring=pt.wiring, part='read', subdir='read', reading=d.get('reading', 'read'),
                 model=d.get('model'), kind=f"{WAVES[lr['wave']]['words']}; {make_arm(pt.arm, point).description}"
                 if point else WAVES[lr['wave']]['words'])
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        r['z_dep'] = (point.get('z') or {}).get('dep')
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the plan: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# the lock

DEFINITIONS: Dict[str, str] = {
    'runner': ("E175's runner and hold: E175's simulate_read of E175's Arm on the base 'fitted' (E136's A1, in E135's "
               "'search' mode: pn_inhadd and pn_inhsc from the coordinates by E136's pn_norm_kws) at the point's four "
               "coordinates, with the depletion's kwargs (bouton_ves_p, bouton_tau_r 1 s) and the pulse's timing "
               "passed through (E136's hold_at extra_kws), both response rates held again at the pulse to E136's "
               "read_targets (megamat at the flies' 0.0915, E134's held targets with each wiring's own APL-off ratio; "
               "validation2, the mixtures and the APL16 input as E136 reads them), built again and run with every "
               "window and the spike times (E175's run_conditions), saved by E175's save_read; a read at 0.5 s by "
               "E181's half_kws (the onset window, E134's reading of the whole half second)"),
    'fit': ("E136's search (fit_arm's Nelder-Mead on log factors with its memo, XATOL, FATOL, BOUND_PENALTY_PER and one "
            "restart from the best point of the first run at half the steps when RESTART_MIN_LEFT or more calls are "
            "left) over five factors in COORDS' order: aplpn (APL->bouton), kckc (KC-KC), inhadd and inhsc (the PN "
            "normalization's two terms), with E136's bounds, and dep, ln(bouton_ves_p / 0.01), bounded to 0.003 to "
            "0.05, recovery 1 s; from the fitted model's point (E181's lock's 'fitted', E175's) with dep 0 (0.01, "
            "E177's setting); first steps E136's FIRST_STEP and ln 3 for dep; 80 calls at most (scipy's maxfev, E136's "
            "count: a call to a point already evaluated after clipping costs no read)"),
    'loss': ("megamat's stage error at 3 s against half a (E136's fit half) on the measure in force (strength by odor, "
             "E139's), E136's StageLoss 'stage_error' over real and M1 (the two wirings' mean views, as E136's loss "
             "over its searched wirings), plus E136's hold penalty (one one-fly unit per 0.1 of relative miss of a "
             "rate more than 0.005 from its target) and the bound penalty; each wiring's stage error and their mean "
             "beside, choosing nothing"),
    'calls': ("a call is a new point of the search (its clipped coordinates not evaluated before): two reads, megamat at "
              "3 s on real and on M1, its point written to points/ and calls_fit.json before its rows are listed; the "
              "driver waits for both rows, scores the call from the saved runs and records its loss; a restarted "
              "driver replays the recorded calls in order without reading them, and a recorded call that the search "
              "does not propose again at its place stops it"),
    'point': ("the fit's point: its best call (the lowest loss, E136's 'best' without single-factor returns), as "
              "'fitpt'; its reads on real and M1 are the call's"),
    'falls': ("megamat's stage error on T against half b at the flies' pulses (T's mean of each wiring's, E181's) lies "
              "under the fitted model's (E175's fitted at the flies' pulses, 1.009) by more than 0.063; a fall between "
              "0.063 and E198's bar at 3 s (0.0742) is a near-tie"),
    'holds': ("E139's class as E181 read it at the flies' pulses (E181's gated_class: E177's e139_class against the "
              "family at the same pulse with E181's spreads, the guard on every view and E181's bar 0.030): 'holds', no "
              "megamat stage and no held-out panel worse than the family's beyond its own spread"),
    'step2_stop': "with no fall at 3 s on T against half b the entry ends at (c) and no panel is read",
    'step3': ("on a fall: megamat at 3 s on P1 and P2 (with the call's real and M1, all eight), validation2 and the "
              "mixtures at 3 s and the APL16 input at 2 s on all eight wirings, by E181's step-2 path; the four "
              "realism bands (E136's apl16_rows) and the APL-effect statistics (E67's full_row, E139's calibrated "
              "parts) for every APL16 read"),
    'step3h': "only on a hold: validation2, the mixtures and the APL16 input at 0.5 s on all eight wirings",
    'twin': ("only on a fall: the same five factors from the same start at the half-second pulse (loss megamat's stage "
             "error at 0.5 s against half a over real and M1), with its point on T at both pulses; a fall is named "
             "the pulse's only beyond the twin's by the bar (the fit's point at 3 s under the twin's point at 3 s by "
             "more than 0.063)"),
    'budget': "230 reads; 400 with the twin (2 + 160 + 8 + 26 + 24 = 220 without it; 168 more with it)",
    'gate': "strength by odor alone; nothing is chosen and no base is named by this entry",
}
OUTCOMES: Dict[str, str] = {
    'rule': '(z), (a), (b), (c): the first that applies; (d) and (e) beside',
    'z': 'Step 0 stops it (2 in 5).',
    'a': 'It falls beyond both bars and holds (1 in 20).',
    'b': 'It falls, and a stage or a panel pays (1 in 4).',
    'c': 'No fall on T against half b (3 in 10).',
    'd': 'A near-tie: a fall between the bars, or halves that disagree. Named; it turns no letter.',
    'e': 'A realism flag on an APL16 read (1 in 6).',
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read at 2 s, with any flag posted as 'Realism flag:'; those reads involve paa, euc "
    "and -aPine at stand-in ORN concentrations; megamat's, validation2's and the mixtures' do not.",
    "Named in advance as hard to defend: an additive term near 3141, which leaves next to no lateral term; a release "
    "probability and a recovery that rest on no measurement; the hold's threshold and APL->KC.",
    "No bound on the late firing is in the fit: the largest spike counts and the late share are recorded for every "
    "call and read (calls_<run>.json, reads_*.csv).",
    "Megamat's response rate is held at the flies' 0.0915 in every read.")
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='loss_mean', point="'the mean over the hemibrain's wiring and M1'",
         chosen=("E136's loss over the searched wirings: StageLoss's 'stage_error', the stage error of the two wirings' "
                 "mean views (row 'common'); each wiring's stage error and their mean are recorded beside for every "
                 "call"),
         why="E136's search is reused, and its loss is the searched wirings' mean views"),
    dict(id='hold_penalty', point="the hold in the loss",
         chosen=("E136's hold penalty on E175's held reads: one one-fly unit per 0.1 of relative miss of every rate more "
                 "than 0.005 from its target, summed over the two reads and both conditions"),
         why="E136's loss adds it; E175's hold is E77's hold_rates, held exactly where it can be"),
    dict(id='dep_coordinate', point="the depletion as a log factor",
         chosen=("dep = ln(bouton_ves_p / 0.01), bounds ln 0.3 to ln 5 (0.003 to 0.05), E136's bound penalty past them; "
                 "first step ln 3 (0.01 to 0.03, E177's and E181's two values); recovery fixed at 1 s"),
         why="E136's coordinates are log factors from the start; the entry gives the range and not the step"),
    dict(id='start', point="'from the fitted model's point with the depletion at 0.01'",
         chosen="E181's lock's 'fitted' coordinates (equal to E175's lock's) and dep 0",
         why="E175's runner reads the fitted model at those coordinates"),
    dict(id='calls', point="'80 calls at most'",
         chosen=("scipy's maxfev 80 over the search's calls, the restart's included (E136's budget and count); a call "
                 "to a point evaluated before costs no read, so at most 80 points and 160 reads"),
         why="E136's MAXFEV is a count of the search's calls"),
    dict(id='restart', point="'one restart at half the steps'",
         chosen=("E136's: where 15 or more calls are left when the first run stops, one restart from the first run's "
                 "best point (the lowest loss, the first such in call order; E136's restart_point) at half the first "
                 "steps with the calls left; a replay finds the same point from the record"),
         why="E136's fit_arm"),
    dict(id='by_claims', point="'by claims, a call's two wirings on two fast lanes where two are free'",
         chosen=("the driver (--part fit) writes each new point to points/ and calls_fit.json, lists its two rows, "
                 "and waits for both; with --lane it reads them itself as a lane (real first; M1 first with "
                 "--reverse), and a second lane (--part read --wait) takes the other; one driver at a time "
                 "(claims/driver-<run>/, released when it stops); a restart replays the record"),
         why="E198's lanes and claims; E136's search needs each loss before its next point"),
    dict(id='start_check', point="a check of the fit's first call (not in the entry; beside)",
         chosen=("the first call's stage error against half a over real and M1 compared with E177's saved reads of "
                 "the same point (fitted-dep0.01 at the flies' pulses) in the score, within 1e-9; it gates nothing"),
         why="E136's start check, on saved runs"),
    dict(id='point', point="'its point'",
         chosen="the best call (the lowest loss); no single-factor returns (E136's 'determined' is not in the entry)",
         why="the entry names the fit's point and no returns"),
    dict(id='falls_reference', point="'under the fitted model's 1.009'",
         chosen=("the fitted model's value read again from E175's saved reads at the score (registered as E181 "
                 "registers it), checked against 1.009 within 0.001"),
         why="E181's and E198's score read it so"),
    dict(id='bar_3s', point="'0.074 beside'",
         chosen="E198's bar at 3 s as its score.json reads it (0.07418...), checked against 0.074 within 0.001",
         why="the entry quotes E198's reading rounded"),
    dict(id='gap_letter', point="a fall between 0.063 and 0.074 that holds",
         chosen=("no letter: (a) needs both bars, (b) needs a stage or a panel that pays, (c) needs no fall; the case "
                 "is named with (d) and goes to planning"),
         why="the letters as written leave it without one"),
    dict(id='identity_z', point="a failed identity",
         chosen=("a failed gate of step I stops every read and is given (z), as E198 and E181 give it; a stage matrix, "
                 "a hold or spike times that differ stop the lanes as an error of the path"),
         why="the entry's (z) names step 0 only; E198's convention"),
    dict(id='step0_source', point="'E201's shares ... otherwise the same reader on those three'",
         chosen=("E201's class_shares.csv once its classes.json is written: per setting '<arm>@flies' the row of kind "
                 "'e139@0.030' (E139's class against the family at E181's bar of record, the classes as scored), the "
                 "'megamat only' share from its 'shares'; E201's letter ((a) all three stand firmly, (b) not) must "
                 "agree with the rule, or step 0 waits for planning; E201's (z) leaves step 0 waiting. Otherwise "
                 "(--fallback) E201's committed reader (E182's, on E181's and E198's saved runs) run on disco with its "
                 "folders pointed at this experiment's step0_e201/ and its committed lock copied there, its parts "
                 "read, step0, c and score, nothing written to E201's folders"),
         why="E182's settings do not include E181's arms; E201's code reads them with E182's reader unchanged"),
    dict(id='holds_bar', point="'\"holds\": E139's class as E181 read it at the flies' pulses'",
         chosen=("E181's gated_class: E177's e139_class against E175's family at the flies' pulses with E181's spreads "
                 "and guard, then E181's apply_bar at E181's bar of record there (0.030 under the family on megamat), "
                 "as E181's classes were read"),
         why="the class as E181 read it includes its bar"),
    dict(id='class_letters', point="which classes are (b)",
         chosen=("(b) for 'megamat only' (the held-out panels pay), \"one stage at another's cost\" and \"strength at "
                 "another view's cost\"; a fall whose class is 'does not improve' or 'no class' is given no letter, "
                 "named for planning"),
         why="'a stage or a panel pays' names those three; the other two pay nothing by name"),
    dict(id='lanes', point="hal's lanes take the half-second reads and the twin, not the fit's calls",
         chosen=("by --pulses 0.5 on hal's lanes (the half-second rows of P, H, W and X; the twin's calls are all at "
                 "0.5 s); any lane may also be held to waves by --waves; every lane needs step I exact for its own "
                 "code state (atlas's own identity)"),
         why="the entry's Requires; the lanes are E198's"),
    dict(id='e200_b', point="'not made if E200 has reported its outcome (b) before the first call'",
         chosen=("E200's results/E200_diagnostic_odors_pn_stage/score.json (or classes.json) letters' 'first' read at "
                 "step 0 and again by the driver before it lists the fit's first call"),
         why="E200's score writes its letters"),
    dict(id='other_wirings', point="'megamat on the two other wirings'",
         chosen="P1 and P2 (the S wirings that the fit did not read); with the call's real and M1, megamat on all eight",
         why="26 reads = 2 + 8 + 8 + 8"),
    dict(id='point_on_T', point="'its point on T against both halves, at both pulses'",
         chosen=("megamat at 3 s and at 0.5 s on T (8 reads), each read against half b and half a (and all the flies "
                 "beside); the change at 0.5 s from E136's A1, a reading beside"),
         why="the design's 8 reads"),
    dict(id='twin_point', point="the twin's point on T",
         chosen="the twin's best call, read on T at 3 s and at 0.5 s (8 reads; 160 + 8 = 168)",
         why="the design's 168"),
    dict(id='code_state', point="the code a read rests on",
         chosen=("E175's code_state over CODE_FILES (this script, E175's and E181's locks, E177's module and E181's "
                 "CODE_FILES) with olfsysm's source_sha256: one digest for every host at the same code, so step I made "
                 "on one host serves the others; a lane refuses without it and refuses uncommitted changes to them"),
         why="E198's and E181's lanes"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E202's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E202\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E202')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def lock_contents(log=print) -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the runner, the fit
    (coordinates, bounds, start, first steps, E136's constants, the call cap), the loss, the falls and holds, the bars
    and the record, the identities, the planned rows and the budgets, step 0's rule and settings, the outcomes, realism,
    OPEN_POINTS, CODE_FILES and the other experiments' locks' sha256."""
    from experiments import E136_stage_population_fit as F
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    lock181 = E181.require_lock(check=False)
    rec = record_of(log)
    start = start_point(lock181)
    planned = planned_rows()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        runner=dict(base=E181.FITTED, e136_arm='A1', panel=PANEL, pulses=dict(P.PULSES), half_pulse=HALF_PULSE,
                    half_kws={k: (v if not isinstance(v, dict) else {kk: list(vv) for kk, vv in v.items()})
                              for k, v in pulse_kws(HALF_PULSE).items()},
                    timing=P.timing_kws(FLIES_PULSE), windows={k: list(v) for k, v in P.windows_for(PANEL)[0].items()},
                    record=P.windows_for(PANEL)[1], depletion_tau=DEP_TAU),
        fit=dict(coords=list(COORDS), e136_coords=list(E136_COORDS), bounds={k: list(v) for k, v in bounds().items()},
                 dep_start=DEP_START, dep_range=list(DEP_RANGE), start=start,
                 first_steps=dict(zip(COORDS, [float(x) for x in first_steps()])), xatol=F.XATOL, fatol=F.FATOL,
                 bound_penalty_per=F.BOUND_PENALTY_PER, restart_min_left=F.RESTART_MIN_LEFT, max_calls=MAX_CALLS,
                 hold_tol=F.HOLD_TOL, hold_miss_per=F.HOLD_MISS_PER, wirings=list(FIT_WIRINGS), half=FIT_HALF,
                 measure='strength', runs={k: dict(v) for k, v in FIT_RUNS.items()},
                 e135_mode=F.require_e135()['mode']),
        bars=dict(bar=BAR, bar_3s=rec['values']['bar_3s'], bar_3s_quoted=BAR_3S_QUOTED, quoted_tol=QUOTED_TOL,
                  ruling="Tom, 2026-12-20 10:40: megamat's bar is 0.063 (E147's spread); 0.074 beside (E198)"),
        record=rec,
        identities=dict(checks={k: dict(v) for k, v in IDENTITIES.items()}, wiring=IDENTITY_WIRING, gate=IDENTITY_GATE,
                        z={'e175': E181.lock_z(lock181, E181.FITTED), 'e181': E181.lock_z(lock181, E181.CELL_ARM)},
                        hold_rtol=E181.HOLD_PARAM_RTOL, window_tol=P.WINDOW_TOL),
        step0=dict(settings=STEP0_SETTINGS, firm=FIRM_SHARE, bar=STEP0_BAR, source=E201_RESULTS, e200=E200_RESULTS,
                   rule=STOP_RULE_ENTRY, rule_as_coded=(
                       "step0_rule: open (the fit made) where every share is read, E200 has not reported (b), and at "
                       "least one of the three 'megamat only' shares (E201's class_shares.csv, kind e139@0.030) is "
                       "under 0.8; closed where all three are 0.8 or more, or E200 has reported (b) (read again by the "
                       "driver before it lists the first call); waiting where a share is missing, E201's letter "
                       "disagrees with the rule, E201 gives (z) or E200's record is written without a letter")),
        waves=WAVES, budget=BUDGET, budget_twin=BUDGET_TWIN,
        reads=dict(planned=[{k: r[k] for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in WAVES},
                   tag='<arm>_<panel>_<wiring>; step I identity-<check>',
                   claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json; the drivers claims/driver-<run>/'),
        outcomes=OUTCOMES, realism=list(REALISM), open_points=list(OPEN_POINTS), code_files=list(CODE_FILES),
        locks=dict(e175=_sha256_file(P.LOCK_COPY), e181=_sha256_file(E181.LOCK_COPY),
                   e181_rulings=_sha256_file(E181.RULINGS_COPY), e175_rulings=_sha256_file(P.RULINGS_COPY)),
        concentrations=H.APPROX_CONC_NOTE,
        holds=("Pratyush's hemibrain only (the family's eight wirings, 'first' claws pinned); no olfsysm change; no "
               "input factor; no panel in the loss; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 "
               "out (E134's lock); the mixtures held out (read, never in a loss)"),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock(log=print) -> dict:
    """The lock (`lock_contents`) written to experiments/E202_lock.json and results/.../lock.json with the same bytes;
    commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the commits."""
    if LOCK_COPY.exists() and M.amendments_of(json.loads(LOCK_COPY.read_text())):
        raise RuntimeError(f'{LOCK_COPY.name} holds amendments: it is not written again (amend it instead)')
    rec = lock_contents(log)
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}; amend it instead')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(_js(rec), indent=1) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    log(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)')
    return rec


def check_lock(lock: Mapping) -> None:
    """ValueError unless the code's planned reads, budgets, waves, coordinates, bounds, start's form, call cap, bars and
    step 0's settings are the lock's."""
    bad = []
    if [{k: r[k] for k in LIST_KEYS} for r in planned_rows()] != list((lock.get('reads') or {}).get('planned') or []):
        bad.append('the planned reads')
    if lock.get('budget') != BUDGET or lock.get('budget_twin') != BUDGET_TWIN or \
            {w: d.get('budget') for w, d in (lock.get('waves') or {}).items()} != \
            {w: d['budget'] for w, d in WAVES.items()}:
        bad.append('the budgets')
    f = lock.get('fit') or {}
    if list(f.get('coords') or []) != list(COORDS) or f.get('max_calls') != MAX_CALLS or \
            [float(x) for x in (f.get('bounds') or {}).get('dep', [])] != list(DEP_BOUNDS) or \
            f.get('dep_start') != DEP_START or list(f.get('wirings') or []) != list(FIT_WIRINGS) or \
            set(f.get('start') or {}) != set(COORDS) or \
            float((f.get('first_steps') or {}).get('dep', np.nan)) != DEP_FIRST_STEP:
        bad.append('the fit')
    b = lock.get('bars') or {}
    if b.get('bar') != BAR or b.get('bar_3s_quoted') != BAR_3S_QUOTED:
        bad.append('the bars')
    s = lock.get('step0') or {}
    if s.get('settings') != STEP0_SETTINGS or s.get('firm') != FIRM_SHARE:
        bad.append('step 0')
    if set((lock.get('identities') or {}).get('checks') or {}) != set(IDENTITIES):
        bad.append('step I')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the committed lock (E190's `amended_lock`: every earlier byte of the lock kept, one
    'amendment_<id>' entry appended with its writing: time, host, the previous lock's sha256, the commits) to
    experiments/E202_lock.json and results/.../lock.json with the same bytes (E197's `write_amendment`); refused unless
    both copies hold the same lock before it. Commit the copy."""
    old_text = LOCK_COPY.read_text()
    fresh(out_dir())
    if not lock_path().exists() or lock_path().read_text() != old_text:
        raise RuntimeError(f'{lock_path()} is not {LOCK_COPY.name}: not amended')
    rec = M.amended_lock(json.loads(old_text), amendment, _sha256_file(LOCK_COPY))
    text = json.dumps(_js(rec), indent=1) + '\n'
    if not text.startswith(old_text.rstrip()[:-1].rstrip()) or not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def part_amend_a1(log=print) -> dict:
    """Writes amendment a1 (AMENDMENT_A1) over the committed lock, refused once written; then commit
    experiments/E202_lock.json before step 0's record is written."""
    lock = require_lock()
    if 'amendment_a1' in lock:
        raise RuntimeError('amendment a1 is in the lock already')
    rec = write_amendment(AMENDMENT_A1)
    log(f"{LABEL}: amendment a1 written to {LOCK_COPY} and {lock_path()} (sha256 {_sha256_file(LOCK_COPY)}, over "
        f"{rec['amendment_a1']['writing']['previous_lock_sha256']}); commit {LOCK_COPY.name} before step 0")
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E202_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's `amended_from`);
    the code's constants the lock's (`check_lock`). PermissionError otherwise. Its sha256 in 'sha256', the shared
    copy's in 'results_sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    mine = LOCK_COPY.read_text()
    if not lock_path().exists() or not M.amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended')
    lock = json.loads(mine)
    check_lock(lock)
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json, refused unless committed and the shared copy is the same or
    the lock before it (E198's `copy_lock`)."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    fresh(out_dir())
    if lock_path().exists():
        cur = lock_path().read_text()
        if cur == mine:
            return _sha256_file(lock_path())
        if not M.amended_from(mine, cur):
            old = json.loads(mine).get('previous_lock_sha256')
            if old != _sha256_file(lock_path()):
                raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended or its successor: not copied')
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(mine)
    os.replace(tmp, lock_path())
    return _sha256_file(lock_path())


# ---------------------------------------------------------------------------
# the CLI

PARTS: Tuple[str, ...] = ('lock', 'amend-a1', 'copy-lock', 'step0', 'identity', 'fit', 'read', 'release', 'list',
                          'score',
                          'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--which', nargs='*', default=list(IDENTITY_KEYS), choices=list(IDENTITY_KEYS),
                    help='--part identity: which checks (both by default)')
    ap.add_argument('--lane', default=None, help="'<host>-<n>' (--part read; --part fit: the driver reads too)")
    ap.add_argument('--fallback', action='store_true',
                    help="--part step0: E201's reader run here first while E201's own score is not out")
    ap.add_argument('--twin', action='store_true', help='--part fit: the twin at 0.5 s (only on a fall)')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--wait', action='store_true', help="--part read: while a driver runs, wait for its next call")
    ap.add_argument('--waves', nargs='*', default=None, choices=list(LANE_WAVES), help='--part read: only these waves')
    ap.add_argument('--pulses', nargs='*', type=float, default=None,
                    help='--part read: only the rows at these pulses (hal: 0.5)')
    ap.add_argument('--wave', default=None, choices=list(GATED_WAVES), help='--part release: only this wave')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
    elif a.part == 'amend-a1':
        part_amend_a1()
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0(a.fallback)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        if rec.get('state') != 'exact':
            raise SystemExit(f"{LABEL} step I is {rec.get('state')}: {rec.get('states')}")
    elif a.part == 'fit':
        part_fit(a.lane, a.twin, a.reclaim, a.max_rss_gb or None, a.reverse)
    elif a.part == 'release':
        part_release(a.wave)
    elif a.part == 'list':
        part_list()
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        print(f'{LABEL} variants.csv: {len(write_variants())} runs', flush=True)
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves, a.wait, a.pulses)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E204, the PN dendrites' fall over the pulse given to the saved models' PN stage as levels (experiment_priorities.md
E204; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in by viki 2026-12-22
18:08 under the idle-host rule; claimed by hal 2026-12-22 18:10; the planner's text in the shared directory's
notes/idle_host_planner_after_E196.md). Code by hal's Opus code subagent.

Whether the calyx, on a PN stage that falls over the pulse as the flies' dendrites do, makes the flies' fall at the PN
boutons and the KC claws, and what megamat's boutons and claws then read in each window. Reads at fixed values with no
new hold, at the half-second pulse; no fit and no search; no input factor; no olfsysm change (olfsysm's committed
`pn_rates`, as E135, E142 and E196's imposed arm ran). Megamat only, at 10^-3: no number involves paa, euc or -aPine.

The rulings (a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 18:50; notes/E204_rulings.md, applied by
hal 2026-12-22 19:13; experiments/E204_rulings.json) are coded here: step 0's line, r, stop rule and shapes on the read
pairs of E135's 28 glomeruli, every loader glomerulus beside (ruling 7); ruling 2's table of the windows' sampling in
step 0's levels; "the boutons' fall alone" as the boutons a third of the way or more without the claws (ruling 15);
the letter of ruling 16 and E205's gate; Part I through the saved imposed read's curve (ruling 12); a wiring whose
reads keep different regions not read (ruling 13); the curve checks (ruling 4), the placement table (ruling 14) and
the clip counts (ruling 6) in the score; the curve's points saved with each record read. OPEN_POINTS' 'reading' gives
each changed reading as coded.

Definitions (the entry's; fixed in experiments/E204_lock.json before any read; OPEN_POINTS say where the code proposes a
reading, each marked "proposed" until a planner rules on it):
- the windows: E196's under amendment a1, from the shared directory's data/megamat_orn_pn_windows/window_tables.csv,
  the seven dendrite flies' read pairs with E136's halves (E196's lock); no trace is read anew;
- the one curve (`Curve`, `curve_from`): the record's dendrite table in the windows' unit (`record_table`), ranked onto
  the base's own PN rates on E135's 28 glomeruli (E135's `rank_assign`), interpolated between its points and flat past
  its ends; the same curve reads every window and arm of a base;
- arm T (`arm_t_table`, `run_t`): each window's dendrite table (`window_table`, E196's rule) through the curve, given to
  the fitted model's PN stage on the 28 glomeruli by `pn_rates` on E142's route, the other glomeruli the fitted model's
  own rates;
- arm L (`arm_l_table`, `run_l`): the fall as late = a x early - b, the line through the bottom and top thirds of the
  fit half's pairs sorted by the mean of their two windows (`thirds_line`); the base's own PN rates taken as the mean of
  the two windows, every glomerulus's early and late rates through the curve (`line_levels`); bases the fitted model
  and the unrefitted family, on E196 step 2's read path;
- the shapes and the dose (`shape_lines`), at the fitted model on arm L's route: the same mean fall as a pure scaling
  and as a pure subtraction, and the line at 1.5 times its fall;
- the reads: megamat at the half-second pulse at the saved megamat factors with no new hold, on the hemibrain's wiring
  and M1; each arm's own record read;
- the measures (`arm_reading`): E196 step 2's reader (`combined_run`, E179's `model_windows` and `model_index`):
  responders kept late over early and the form index at the boutons and the claws; beside, the KC somata's responders
  and the boutons' and claws' error in each window against that window's flies (E173's reader, `window_errors`), as
  the change from the arm's record read;
- the classes (`arm_class`), "nearer late" (`nearer_late`), the letter and E205's gate (`outcome`).

Steps (the entry's Design): 0 the lock (`part_step0`, `part_lock`; no model); I the identities (each arm's record read;
`part_identity`); 1 arms T and L, early and late; 2 the shapes and the dose. The read list (`planned_rows`, 30 reads,
32 at most) is in the lock; every read is refused (`require_lock_final`) until the lock is final and committed.

Parts (CLI `--part`): step0; lock (the draft; --final the final lock from experiments/E204_rulings.json); plan; list;
read --lane <host>-<n> [--reverse]; identity; score.

Outputs: results/E204_dendrite_fall_levels/ (step0.json, lock_draft.json, lock.json, read_list.csv,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, identity.json, score.csv, window_errors.csv,
placement.csv, classes.json); the model runs in outputs/E204_dendrite_fall_levels/read/ (archived to
data/model_outputs/).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part lock          # the draft; commit it
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part lock --final  # once ruled; commit it
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part plan
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 nice -n 10 ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels \\
        --part read --lane hal-1
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import socket
import sys
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E204_dendrite_fall_levels'
SCRIPT = 'experiments/E204_dendrite_fall_levels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E204_lock.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E204_rulings.json'
LOCK_NAME = 'lock.json'
DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43'
CANONICAL_NAME = "the PN dendrites' fall over the pulse given to the saved models as levels"
ENTRY = ("experiment_priorities.md item E204 (planned by " + PLANNER + "; moved in by viki 2026-12-22 18:08 under the "
         "idle-host rule with Tom's word of 2026-12-21 about 10:33, \"plan some new experiments and get all the hosts "
         "going please\"; claimed by hal 2026-12-22 18:10)")
SPEC_NOTE = 'notes/idle_host_planner_after_E196.md'
PANEL = 'megamat'
WIRINGS: Tuple[str, ...] = ('real', 'M1')       # the hemibrain's wiring and M1 (Tom, 2026-12-20 10:11)
BASES: Tuple[str, ...] = ('A1', 'F')
BASE_WORDS: Dict[str, str] = {'A1': "the fitted model (E136's A1 at its fitted point, E171's base A1)",
                              'F': "the unrefitted family (E171's base F)"}
WINDOWS: Tuple[str, ...] = ('record', 'early', 'late')
SHAPES: Tuple[str, ...] = ('scaling', 'subtraction', 'dose')
STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')
HALVES: Tuple[str, ...] = ('fit', 'held')
# the windows' unit (OPEN_POINTS 'unit'): E196's window tables' single-sample noise units, the unit E196's imposed arm
# read the windows' dendrite tables in; dF/F beside
UNIT = 'noise'
UNIT_COLUMNS: Dict[str, Tuple[str, str, str]] = {'noise': ('early', 'late', 'lab'),
                                                 'dff': ('early_dff', 'late_dff', 'lab_dff')}
WINDOWS_DATA = 'megamat_orn_pn_windows'
E196_LOCK = H.HERE / 'experiments' / 'E196_lock.json'
E196_IMPOSED_RECORD = 'A1_imposed_record_megamat_{wiring}'     # E196's imposed arm's identity read (E142's saved run)
STOP_R = 0.95                                   # "r under 0.95 over the read pairs" stops arm L
DOSE = 1.5                                      # "the line at 1.5 times its fall"
KEPT_NOT_CARRY = 0.90                           # "the boutons keep 0.90 or more on both wirings"
PART_SHARE = 1.0 / 3.0                          # "a third of the way or more from the arm's record to the flies'"
BASE_VALUE = 1.0                                # the arm's record read in both windows keeps every responder
# "the stage's spread (0.015 at the boutons, 0.017 at the claws)": "nearer late" and Part I's tolerance (proposed)
SPREADS: Dict[str, float] = {'pn_bouton': 0.015, 'kc_claw': 0.017}
# the flies' late over early and its 90 % interval (E173's part_change_summary.csv, criterion 'stage'; E196's
# DOWNSTREAM, which the entry quotes rounded as 0.62 to 0.73 and 0.456 to 0.578)
DOWNSTREAM: Dict[str, Dict[str, float]] = {
    'pn_bouton': dict(late_over_early=0.6782519427728274, lo=0.6249540530143217, hi=0.7319847573071634),
    'kc_claw': dict(late_over_early=0.5048988170272599, lo=0.45636379276248984, hi=0.5780048788396354)}
OWN_TOL_HZ = 1e-9                               # arm L: an entry this near its own rate is set to it, and not clipped
READ_CAP = 32
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
WAIT_S = 60.0                                   # a lane's poll while Part I runs on another lane
WAIT_MAX_S = 4 * 3600.0
# test hooks: {'results': ..., 'local': ..., 'windows': <window_tables.csv>} replace the folders and the file
DIRS: Dict[str, Path] = {}

CLASS_WORDS: Dict[str, str] = {
    'makes': ("makes the fall: inside the flies' intervals at both stages on both wirings (0.62 to 0.73 at the "
              "boutons, 0.456 to 0.578 at the claws), with the index over 1"),
    'part': "a part: a third of the way or more from the arm's record to the flies' at both stages on both wirings",
    'boutons_alone': ("the boutons' fall alone: the boutons a third of the way or more from the arm's record to the "
                      "flies' on both wirings (0.893 or less kept), where 'a part' fails at the claws (over 0.835 on a "
                      "wiring) (ruling 15)"),
    'not_carry': 'does not carry: the boutons keep 0.90 or more on both wirings',
    'near_tie': ("a near-tie: the wirings disagree on the boutons' third of the way or on 'does not carry'; it is "
                 "named and turns no letter (ruling 15)"),
    'none': ("no class: the wirings agree and none of the classes holds on both, as with the boutons between 0.893 and "
             "0.90 kept on both wirings (ruling 15)"),
    'not_read': ("not read: a wiring whose record, early and late reads do not keep the same regions at a stage has no "
                 "kept, no index and no class there, and is named (ruling 13)"),
    'not_scored': ("not scored: the curves of the arm's record, early and late reads differ on a wiring (ruling 4); "
                   "named"),
}
LETTER_OF_CLASS: Dict[str, Optional[str]] = {'makes': 'a', 'part': 'b', 'boutons_alone': 'b', 'not_carry': 'c',
                                             'near_tie': None, 'none': None, 'not_read': None, 'not_scored': None}
# the classes that carry "a part or more" (ruling 16's (b))
CARRIES: Tuple[str, ...] = ('makes', 'part', 'boutons_alone')
# the outcomes and chances under the rulings (the entry's "Outcomes under the rulings", hal 2026-12-22 19:13); the
# entry's first ones beside (OUTCOMES_ENTRY, CHANCES_ENTRY)
OUTCOMES: Dict[str, str] = {
    'z': 'Part I fails. It stops.',
    'a': "Both arms make the flies' fall at both stages.",
    'b': "Both arms carry a part or more: a part at both stages, or the boutons' fall alone.",
    'c': 'In both arms the calyx does not carry it: the boutons keep 0.90 or more on both wirings.',
    'near_tie': ("No letter, a near-tie: the arms or the wirings fall on both sides of an edge. Named with each arm's "
                 "class."),
    'd': 'The shape matters: the line or the subtraction gives an index over 1 where the scaling does not.',
    'e': "Nearer the late window's flies: megamat's boutons and claws read nearer the late window's flies.",
}
CHANCES: Dict[str, str] = {'z': '1 in 12', 'a': '1 in 15', 'b': '3 in 5', 'c': '1 in 10', 'near_tie': '3 in 20',
                           'd': '1 in 5', 'e': '1 in 6'}
OUTCOMES_ENTRY: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'a': "The calyx makes the flies' fall at both stages from the dendrites' levels.",
    'b': "A part of it at both stages, or the boutons' fall alone.",
    'c': 'The calyx does not carry it.',
    'd': 'The shape matters: the line or the subtraction gives an index over 1 where the scaling does not.',
    'e': "Megamat's boutons and claws read nearer the late window's flies.",
}
CHANCES_ENTRY: Dict[str, str] = {'z': '1 in 10', 'a': '1 in 4', 'b': '2 in 5', 'c': '1 in 6', 'd': '1 in 3',
                                 'e': '1 in 4'}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE: Tuple[str, ...] = ('d', 'e')
FOLLOWS: Dict[str, str] = {
    'a': ("the fall asked of the calyx since E175 is, in whole or in part, the antennal lobe's. E205's gate is met on "
          "this side."),
    'b': ("the fall asked of the calyx since E175 is, in whole or in part, the antennal lobe's. E205's gate is met on "
          "this side."),
    'c': "the calyx takes back a fall made before it. E205's gated step is not run. Stated as it stands.",
    'near_tie': "a near-tie meets E205's gate, 'neither (z) nor (c)' (ruling 16).",
    'e': "a lead for megamat's stage error at the flies' pulses. It classes nothing.",
    'either': "no fit is made here, and the window of record stays every stage's reading.",
}
NEAR_TIE_WORDS = 'A near-tie: the wirings, or arms T and L, disagree. It is named and turns no letter.'
# E205's gate on this side (E205's entry: "E204 gives neither (z) nor (c)"; ruling 16)
E205_GATE_WORDS = ("E205's gate on this side: 'met' where the letter is neither (z) nor (c) ((a), (b) or a near-tie, "
                   "ruling 16), 'not met' with (z) or (c), 'pending' until every listed read is done or Part I fails")
ARM_L_FLAG_WORDS = ("a near-tie in which arm L does not carry on both wirings: said so in the Status and in chat, "
                    "since arm L is the arm nearest E205's term (ruling 16)")
# ruling 11: every table that sets the arms side by side says at which parameters each runs
ROUTE_WORDS: Dict[str, str] = {
    'e142': ("the saved parameters of E142's step from the PN dendrites to the PN boutons (E142's saved run; arm T)"),
    'read': "the base's own saved megamat parameters (E195's start_of; arm L and the shapes)"}
# ruling 2 (D3), stated wherever arm T's early read is set against its record read
D3_WORDS = ("arm T's windows sit above its record table because the flies that do not read a pair take their first "
            "sample on the rise (ruling 2; step 0's levels['sampling']): arm T's late against early is a fall within "
            "the arm, placed above arm L's")
LEAD_WORDS = ("the stop rule holds: arm L is not run and arm T alone is read, as a lead (proposed: its class is given, "
              "and no letter of record)")

# an arm of the read list: the arm's key, its base, its route ('e142': E142's main arm on A1's own PN stage at E142's
# saved run's parameters, E196's imposed arm; 'read': E196 step 2's read path at the base's saved megamat parameters),
# the line it reads (a key of step 0's shapes) and the step its early and late reads belong to
ARMS: Tuple[dict, ...] = (
    dict(arm='T', base='A1', route='e142', line=None, step='1'),
    dict(arm='L', base='A1', route='read', line='line', step='1'),
    dict(arm='L', base='F', route='read', line='line', step='1'),
    dict(arm='scaling', base='A1', route='read', line='scaling', step='2'),
    dict(arm='subtraction', base='A1', route='read', line='subtraction', step='2'),
    dict(arm='dose', base='A1', route='read', line='dose', step='2'),
)
ARM_WORDS: Dict[str, str] = {
    'T': ("arm T, the tables: each window's dendrite table through the one curve on E135's 28 glomeruli, the fitted "
          "model's PN stage by pn_rates on E142's route"),
    'L': ("arm L, the line: late = a x early - b through the thirds of the fit half's pairs, the base's own PN rates "
          "as the windows' mean, every glomerulus through the one curve"),
    'scaling': "the same mean fall as a pure scaling (late = s x early), at the fitted model on arm L's route",
    'subtraction': "the same mean fall as a pure subtraction (late = early - c), at the fitted model on arm L's route",
    'dose': "the line at 1.5 times its fall, at the fitted model on arm L's route",
}
STEP1_KEYS: Tuple[str, ...] = ('T_A1', 'L_A1', 'L_F')
STEP2_KEYS: Tuple[str, ...] = tuple(f'{s}_A1' for s in SHAPES)


# ---------------------------------------------------------------------------
# paths and small helpers

def results_dir() -> Path:
    """<shared>/results/E204_dendrite_fall_levels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E204_dendrite_fall_levels/[part] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads are written and read: outputs/E204_dendrite_fall_levels/read/, then the archive's."""
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT / 'read']


def windows_path() -> Path:
    return Path(DIRS['windows']) if 'windows' in DIRS else H.shared_dir() / 'data' / WINDOWS_DATA / 'window_tables.csv'


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _E196():
    from experiments import E196_input_pulse_windows as E196
    return E196


def _E135():
    from experiments import E135_antennal_lobe_dendrites as E135
    return E135


def _E179():
    from experiments import E179_fall_form as E179
    return E179


def _E173():
    from experiments import E173_stage_windows as E173
    return E173


def _jsonable(x):
    return _E196()._jsonable(x)


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _frame_sha(df: pd.DataFrame) -> str:
    from experiments.E77_input_screen import frame_sha256
    return frame_sha256(df)


def lock_sha(rec: Mapping) -> str:
    """E168's rule (E196's `lock_sha`): the sha256 of the JSON (sorted keys) without 'sha256', 'time' and 'host'."""
    return _E196().lock_sha(rec)


def e135_glomeruli() -> List[str]:
    """E135's 28 shared glomeruli (its lock's)."""
    return [str(g) for g in _E135().read_lock()['glomeruli']]


def e135_odors() -> List[str]:
    """Megamat's 17 odors in E135's order."""
    return list(_E135().MEGAMAT_ODORS)


# ---------------------------------------------------------------------------
# step 0: the windows, the line, the record against the windows' mean (no model)

def window_tables() -> pd.DataFrame:
    """E196's window tables (the shared directory's data/megamat_orn_pn_windows/window_tables.csv: per stage, fly,
    glomerulus ('unit') and odor the a1 windows' trial means over read repeats, the lab window's, in dF/F and in
    single-sample noise units, and whether the pair is read)."""
    wt = pd.read_csv(windows_path())
    wt['fly'] = wt.fly.astype(str)
    wt['unit'] = wt.unit.astype(str)
    wt['odor'] = wt.odor.astype(str)
    wt['pair_read'] = wt.pair_read.astype(str).str.lower().isin(['true', '1'])
    return wt


def dendrite_flies(lock196: Optional[Mapping] = None) -> dict:
    """The dendrite flies read under E196's amendment a1 and E136's halves of them ('flies', 'halves': 'fit' and
    'held'), from E196's committed final lock (its 'flies_read_a1'). RuntimeError if that lock is not final."""
    lk = _read_json(E196_LOCK) if lock196 is None else dict(lock196)
    if lk.get('status') != 'locked':
        raise RuntimeError(f"E196's lock is not final ({lk.get('status')!r})")
    d = lk['flies_read_a1']['pn_dendrite']
    return dict(flies=[str(f) for f in d['flies']], halves={h: [str(f) for f in d['halves'][h]] for h in HALVES},
                e196_lock_sha256=lk.get('sha256'))


def read_pairs(wt: pd.DataFrame, flies: Optional[Sequence[str]] = None, units: str = UNIT,
               glomeruli: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The dendrites' read pairs (`pair_read`) of `flies` (default all) on `glomeruli` (default every loader glomerulus;
    step 0 reads E135's 28, ruling 7): rows fly, glomerulus, odor and their early, late and lab values (each fly's mean
    over the pair's read repeats; the lab window's trial mean) in `units` ('noise' or 'dff'), rows with a value missing
    dropped."""
    e, l, lab = UNIT_COLUMNS[units]
    x = wt[(wt.stage == 'pn_dendrite') & wt.pair_read]
    if flies is not None:
        x = x[x.fly.isin([str(f) for f in flies])]
    if glomeruli is not None:
        x = x[x.unit.isin([str(g) for g in glomeruli])]
    out = pd.DataFrame(dict(fly=x.fly.to_numpy(), glomerulus=x.unit.to_numpy(), odor=x.odor.to_numpy(),
                            early=x[e].to_numpy(dtype=float), late=x[l].to_numpy(dtype=float),
                            lab=x[lab].to_numpy(dtype=float)))
    return out.dropna(subset=['early', 'late', 'lab']).reset_index(drop=True)


def thirds_line(early: np.ndarray, late: np.ndarray) -> dict:
    """The line late = a x early - b through the bottom and top thirds of pairs sorted by the mean of their two windows
    (OPEN_POINTS 'line_pairs'): the order sorted stably, split by np.array_split into three (sizes within one, the
    larger first), the line through the bottom third's (mean early, mean late) and the top third's. Returns a, b, the
    two points, n, and beside the pairs' mean early, late and fall (early - late)."""
    e, l = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    ok = np.isfinite(e) & np.isfinite(l)
    e, l = e[ok], l[ok]
    if len(e) < 3:
        raise ValueError(f'{len(e)} pairs: the thirds need 3')
    order = np.argsort((e + l) / 2, kind='stable')
    parts = np.array_split(order, 3)
    eb, lb = float(e[parts[0]].mean()), float(l[parts[0]].mean())
    et, lt = float(e[parts[2]].mean()), float(l[parts[2]].mean())
    if et == eb:
        raise ValueError('the thirds have the same mean early value')
    a = (lt - lb) / (et - eb)
    b = a * eb - lb
    return dict(a=float(a), b=float(b), n=int(len(e)), n_bottom=int(len(parts[0])), n_top=int(len(parts[2])),
                early_bottom=eb, late_bottom=lb, early_top=et, late_top=lt, mean_early=float(e.mean()),
                mean_late=float(l.mean()), mean_fall=float((e - l).mean()))


def lab_vs_mean_r(pairs: pd.DataFrame) -> float:
    """Pearson's r of the lab's value against the mean of the two windows over `pairs` (`read_pairs`' rows)."""
    m = (pairs.early.to_numpy(dtype=float) + pairs.late.to_numpy(dtype=float)) / 2
    lab = pairs.lab.to_numpy(dtype=float)
    ok = np.isfinite(m) & np.isfinite(lab)
    if ok.sum() < 3:
        return float('nan')
    return float(np.corrcoef(lab[ok], m[ok])[0, 1])


def stop_rule(r: float, lines: Mapping[str, Mapping[str, float]], r_min: float = STOP_R) -> dict:
    """Step 0's stop rule: arm L is not run (and arm T alone is read, as a lead) where the lab's value does not follow
    the mean of the two windows (r under `r_min`, or not finite) or the halves' lines ('fit', 'held') differ in the sign
    of b (np.sign: a b of exactly 0 has its own sign)."""
    signs = {h: float(np.sign(float(lines[h]['b']))) for h in HALVES}
    r_low = (not np.isfinite(r)) or r < r_min
    differ = len(set(signs.values())) > 1
    why = []
    if r_low:
        why.append(f'r {r:.4f} under {r_min}')
    if differ:
        why.append(f"the halves' b differ in sign {signs}")
    return dict(stop=bool(r_low or differ), r=float(r), r_min=float(r_min), b_signs=signs, r_low=bool(r_low),
                signs_differ=bool(differ), why='; '.join(why) or 'neither: arm L runs')


def shape_lines(line: Mapping[str, float], mean_early: float, dose: float = DOSE) -> Dict[str, Dict[str, float]]:
    """(a, b) of each line arm L's route reads (OPEN_POINTS 'shapes'), with its mean fall at `mean_early` (the fit
    half's pairs' mean early value): 'neutral' (1, 0: the arm's record); 'line' (the line's own); 'scaling' (late = s x
    early, s set so that its mean fall (1 - s) x mean_early is the line's, (1 - a) x mean_early + b); 'subtraction'
    (late = early - c, c the line's mean fall); 'dose' (the line at `dose` times its fall: a' = 1 - dose (1 - a),
    b' = dose b)."""
    a, b, e = float(line['a']), float(line['b']), float(mean_early)
    if not e > 0:
        raise ValueError(f'mean early {e}: the scaling needs a positive mean')
    fall = (1 - a) * e + b
    out = dict(neutral=dict(a=1.0, b=0.0), line=dict(a=a, b=b), scaling=dict(a=1 - fall / e, b=0.0),
               subtraction=dict(a=1.0, b=fall), dose=dict(a=1 - dose * (1 - a), b=dose * b))
    for k, v in out.items():
        v['mean_fall'] = float((1 - v['a']) * e + v['b'])
    return out


def record_table(wt: pd.DataFrame, glomeruli: Sequence[str], odors: Sequence[str], units: str = UNIT) -> pd.DataFrame:
    """The record's dendrite table in the windows' unit (OPEN_POINTS 'record_table'): per glomerulus and odor the mean
    over every dendrite fly with the pair of its lab-window trial mean (E196's `dendrite_table`'s value where no fly
    reads a pair), on `glomeruli` x `odors`. RuntimeError where an entry is missing (the rank rule needs every one)."""
    lab = UNIT_COLUMNS[units][2]
    d = wt[wt.stage == 'pn_dendrite']
    rec = d.groupby(['unit', 'odor'])[lab].mean().unstack('odor')
    rec.index = [str(i) for i in rec.index]
    rec.columns = [str(c) for c in rec.columns]
    out = rec.reindex(index=list(glomeruli), columns=list(odors)).astype(float)
    miss = int((~np.isfinite(out.to_numpy())).sum())
    if miss:
        raise RuntimeError(f"the record's dendrite table lacks {miss} entries on {len(glomeruli)} x {len(odors)}")
    return out


def window_table(wt: pd.DataFrame, window: str, glomeruli: Sequence[str], odors: Sequence[str],
                 units: str = UNIT) -> pd.DataFrame:
    """A window's dendrite table (E196's rule, its `dendrite_table` in noise units): per glomerulus and odor the mean
    over the flies that read the pair of each fly's mean over its read repeats, the record's value (`record_table`)
    where no fly reads it; on `glomeruli` x `odors`."""
    if window not in ('early', 'late'):
        raise ValueError(f'{window=}')
    col = UNIT_COLUMNS[units][0 if window == 'early' else 1]
    out = record_table(wt, glomeruli, odors, units).copy()
    x = wt[(wt.stage == 'pn_dendrite') & wt.pair_read]
    win = x.groupby(['unit', 'odor'])[col].mean()
    for (g, o), v in win.items():
        if str(g) in out.index and str(o) in out.columns and np.isfinite(v):
            out.loc[str(g), str(o)] = float(v)
    return out


def sampling_table(wt: pd.DataFrame, flies: Sequence[str], glomeruli: Sequence[str], odors: Sequence[str]) -> dict:
    """Ruling 2's table, of record: why the windows sit above the record table. On the `glomeruli` x `odors` entries
    held by both kinds of fly (the rows of the dendrite `flies` with both of the entry's in-pulse samples, entry_early
    and entry_late, in noise units: an entry held by a fly that reads the pair, `pair_read`, and by one that does not),
    per kind of fly ('read', 'not_read') the mean over those entries of each entry's mean over its flies of the lab
    window ('lab'), the first and second in-pulse samples ('entry_early', 'entry_late') and the larger of the two
    ('larger', per fly). NaN where no entry is held by both."""
    d = wt[(wt.stage == 'pn_dendrite') & wt.fly.isin([str(f) for f in flies]) &
           wt.unit.isin([str(g) for g in glomeruli]) & wt.odor.isin([str(o) for o in odors])]
    d = d.dropna(subset=['entry_early', 'entry_late', 'lab']).assign(
        larger=lambda x: np.maximum(x.entry_early.to_numpy(dtype=float), x.entry_late.to_numpy(dtype=float)))
    kinds = d.groupby(['unit', 'odor']).pair_read.agg(n_read='sum', n='size')
    both = kinds[(kinds.n_read > 0) & (kinds.n_read < kinds.n)].index
    d = d.set_index(['unit', 'odor'])
    d = d[d.index.isin(both)].reset_index()
    cols = ('lab', 'entry_early', 'entry_late', 'larger')
    out = dict(n_entries=int(len(both)), units='noise',
               note=("on the entries held by both kinds of fly (rows with both of the entry's in-pulse samples): per "
                     "kind the mean over the entries of each entry's mean over its flies (ruling 2)"))
    for k, flag in (('read', True), ('not_read', False)):
        g = d[d.pair_read == flag]
        m = g.groupby(['unit', 'odor'])[list(cols)].mean()
        out[k] = {c: (float(m[c].mean()) if len(m) else float('nan')) for c in cols}
        out[k]['n_rows'] = int(len(g))
    return out


def ends_counts(x_lo: float, x_hi: float, levels: np.ndarray) -> dict:
    """How many `levels` lie below the curve's first point and above its last (the curve is flat there)."""
    v = np.asarray(levels, dtype=float).ravel()
    return dict(below=int((v < x_lo).sum()), above=int((v > x_hi).sum()), n=int(np.isfinite(v).sum()))


def e142_preview(glomeruli: Sequence[str]) -> Optional[dict]:
    """Information for OPEN_POINTS 'outside': on E142's saved tables of A1's PN rates (megamat_a1stage_imposed_<wiring>:
    the 28 glomeruli rank for rank, clipped, the others A1's own rates), how many of the other glomeruli's entries lie
    outside the 28's range. None where a table is not on hand. No model is run."""
    E196 = _E196()
    out = {}
    for w in WIRINGS:
        try:
            t = E196.e142_saved_table(f'megamat_a1stage_imposed_{w}')
        except (FileNotFoundError, OSError):
            return None
        t = t.copy()
        t.index = [str(i) for i in t.index]
        gl = [g for g in glomeruli if g in t.index]
        a, o = t.loc[gl].to_numpy(dtype=float), t.drop(index=gl).to_numpy(dtype=float)
        out[w] = dict(range_28=[float(np.nanmin(a)), float(np.nanmax(a))], n_other=int(o.size),
                      other_above=int((o > np.nanmax(a)).sum()), other_below=int((o < np.nanmin(a)).sum()),
                      rows_above=[g for g in t.drop(index=gl).index if (t.loc[g] > np.nanmax(a)).any()])
    return out


def step0(wt: Optional[pd.DataFrame] = None, flies: Optional[Mapping] = None,
          glomeruli: Optional[Sequence[str]] = None, odors: Optional[Sequence[str]] = None,
          preview: bool = True) -> dict:
    """Step 0's numbers from the window tables alone (no model): in the windows' unit (UNIT) and in dF/F beside, on
    the read pairs of E135's 28 glomeruli (ruling 7; `by_unit`), the line on the fit half, on the held-out half and on
    all flies, each fly's line, r of the lab's value against the windows' mean over every read pair; the stop rule (in
    UNIT; ruling 8); the shapes' lines (ruling 10); the same on every loader glomerulus beside (`all_glomeruli`, the
    draft's numbers, turning nothing); the record's table on the 28 and its range (the curve's points), the entries arm
    L's levels and arm T's windows put past its ends, and the windows' levels against the record's, with ruling 2's
    table of their sampling (`sampling_table`); the read list."""
    wt = window_tables() if wt is None else wt
    fl = dendrite_flies() if flies is None else dict(flies)
    gl = e135_glomeruli() if glomeruli is None else list(glomeruli)
    od = e135_odors() if odors is None else list(odors)

    def lines_on(glom: Optional[Sequence[str]]) -> dict:
        by = {}
        for u in UNIT_COLUMNS:
            allp = read_pairs(wt, fl['flies'], u, glom)
            lines = {}
            for h in HALVES:
                hp = read_pairs(wt, fl['halves'][h], u, glom)
                lines[h] = thirds_line(hp.early, hp.late)
            lines['all'] = thirds_line(allp.early, allp.late)
            per_fly = {f: thirds_line(g.early, g.late) for f, g in allp.groupby('fly') if len(g) >= 3}
            r = lab_vs_mean_r(allp)
            by[u] = dict(lines=lines, per_fly={f: dict(a=v['a'], b=v['b'], n=v['n']) for f, v in per_fly.items()},
                         slope_range=[min(v['a'] for v in per_fly.values()), max(v['a'] for v in per_fly.values())],
                         r=r, n_pairs=int(len(allp)), stop=stop_rule(r, lines))
        return by

    by_unit = lines_on(gl)
    by_all = lines_on(None)
    loader_gl = sorted(set(read_pairs(wt, fl['flies'])['glomerulus']))
    main = by_unit[UNIT]
    stop = main['stop']
    shapes = shape_lines(main['lines']['fit'], main['lines']['fit']['mean_early'])
    rec = record_table(wt, gl, od)
    x = rec.to_numpy(dtype=float).ravel()
    lo, hi = float(x.min()), float(x.max())
    ends_l = {}
    for k, v in shapes.items():
        e, l = line_levels(x, v['a'], v['b'])
        ends_l[k] = dict(early=ends_counts(lo, hi, e), late=ends_counts(lo, hi, l))
    ends_t, levels, tabs = {}, dict(record=float(x.mean())), {}
    for w in ('early', 'late'):
        tabs[w] = window_table(wt, w, gl, od)
        t = tabs[w].to_numpy(dtype=float).ravel()
        ends_t[w] = ends_counts(lo, hi, t)
        levels[w] = float(t.mean())
    repl = (tabs['early'] != rec).to_numpy() | (tabs['late'] != rec).to_numpy()
    rd_all = wt[(wt.stage == 'pn_dendrite') & wt.pair_read].groupby(['unit', 'odor'])[UNIT_COLUMNS[UNIT][2]].mean()
    rd = rd_all[rd_all.index.get_level_values('unit').isin(gl) & rd_all.index.get_level_values('odor').isin(od)]

    def pair_means(rp: pd.DataFrame) -> dict:
        return dict(lab=float(rp.lab.mean()), early=float(rp.early.mean()), late=float(rp.late.mean()),
                    windows_mean=float(((rp.early + rp.late) / 2).mean()), n=int(len(rp)))

    levels.update(
        n_replaced=int(repl.sum()),
        on_replaced={k: float(v.to_numpy(dtype=float)[repl].mean()) for k, v in dict(record=rec, **tabs).items()},
        read_pairs=pair_means(read_pairs(wt, fl['flies'], glomeruli=gl)),
        read_pairs_all_glomeruli=pair_means(read_pairs(wt, fl['flies'])),
        record_reading_flies_only=float(rd.mean()),
        record_reading_flies_only_all_glomeruli=float(rd_all.mean()),
        sampling=sampling_table(wt, fl['flies'], gl, od))
    rec_out = dict(
        units=UNIT, flies=fl, glomeruli=gl, odors=od, by_unit=by_unit,
        all_glomeruli=dict(glomeruli=loader_gl, by_unit=by_all,
                           note=("every loader glomerulus's read pairs (VA4 with E135's 28): the draft's numbers, "
                                 "beside, turning nothing (ruling 7)")),
        stop=stop, shapes=shapes,
        record_table=dict(sha256=_frame_sha(rec), range=[lo, hi], n=int(x.size), mean=float(x.mean())),
        ends=dict(arm_L_on_the_28=ends_l, arm_T_windows=ends_t,
                  note=("arm L's levels on E135's 28 glomeruli, whose own rates map back to the record's values rank "
                        "for rank (the same values, in the model's arrangement), and arm T's window tables, against "
                        "the record's range; past it the curve is flat")),
        levels=dict(levels, note=("each table's mean over E135's 28 x 17 entries, in the windows' unit; on the entries "
                                  "a window replaces; over the read pairs on the 28 (each fly's; every loader "
                                  "glomerulus beside); the mean over the 28 x 17 pairs of the reading flies' lab "
                                  "values (information); and ruling 2's table of the windows' sampling, of record")),
        windows_file=dict(path=str(windows_path()).replace(str(H.shared_dir()), '<shared>'),
                          sha256=_sha256_file(windows_path())),
        reads=planned_rows(stop=bool(stop['stop'])))
    if preview:
        rec_out['e142_preview'] = e142_preview(gl)
    return json.loads(json.dumps(_jsonable(rec_out)))


def part_step0(log=print) -> dict:
    """Step 0's numbers (`step0`) to results/.../step0.json. Reads the window tables and saved tables only."""
    rec = dict(step0(), host=_host(), time=_now(), commits=_commits())
    _write_json(results_dir() / 'step0.json', rec)
    m = rec['by_unit'][UNIT]
    log(f"E204 step 0 ({UNIT}, E135's 28): fit half a {m['lines']['fit']['a']:.4f} b {m['lines']['fit']['b']:.4f} "
        f"({m['lines']['fit']['n']} pairs); held a {m['lines']['held']['a']:.4f} b {m['lines']['held']['b']:.4f} "
        f"({m['lines']['held']['n']}); r {m['r']:.4f}; stop {rec['stop']['stop']} ({rec['stop']['why']}); "
        f"{len(rec['reads'])} reads")
    return rec


# ---------------------------------------------------------------------------
# the one curve and the arms' tables

def _tied_means(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """(the unique values of sorted `x`, each one's `y`): the y they share where they are equal (exactly, as E135's
    rank_assign gives tied values one rate), else their mean."""
    starts = np.r_[0, np.nonzero(np.diff(x))[0] + 1]
    lo, hi = np.minimum.reduceat(y, starts), np.maximum.reduceat(y, starts)
    mean = np.add.reduceat(y, starts) / np.diff(np.r_[starts, len(x)])
    return x[starts], np.where(lo == hi, lo, mean)


class Curve:
    """The one curve of a base (OPEN_POINTS 'curve'): points (x, y), x the record's dendrite values in the windows'
    unit and y the base's own PN rates they were ranked onto; tied x share their y's mean (E135's `rank_assign` gives
    them one value); interpolated linearly between points (np.interp) and flat past the ends. `inverse` maps a rate
    inside [y first, y last] back to a dendrite value (tied y take their x's mean) and gives NaN outside."""

    def __init__(self, x: np.ndarray, y: np.ndarray):
        x, y = np.asarray(x, dtype=float).ravel(), np.asarray(y, dtype=float).ravel()
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        if len(x) < 2:
            raise ValueError('a curve needs two points')
        o = np.argsort(x, kind='stable')
        x, y = x[o], y[o]
        self.x, self.y = _tied_means(x, y)
        if np.any(np.diff(self.y) < 0):
            raise ValueError('the curve is not monotone: its rates fall where the dendrites rise')
        self._iy, self._ix = _tied_means(self.y, self.x)

    def __call__(self, v):
        a = np.asarray(v, dtype=float)
        out = np.interp(a, self.x, self.y)
        return np.where(np.isfinite(a), out, np.nan)

    def inverse(self, r):
        a = np.asarray(r, dtype=float)
        inside = np.isfinite(a) & (a >= self._iy[0]) & (a <= self._iy[-1])
        out = np.interp(a, self._iy, self._ix) if len(self._iy) > 1 else np.full(a.shape, self._ix[0])
        return np.where(inside, out, np.nan)

    @property
    def x_range(self) -> Tuple[float, float]:
        return float(self.x[0]), float(self.x[-1])

    @property
    def y_range(self) -> Tuple[float, float]:
        return float(self.y[0]), float(self.y[-1])

    def sha256(self) -> str:
        h = hashlib.sha256(np.ascontiguousarray(self.x, dtype='<f8').tobytes())
        h.update(np.ascontiguousarray(self.y, dtype='<f8').tobytes())
        return h.hexdigest()

    def record(self, points: bool = False) -> dict:
        """The curve's record; with `points` its points too ('x', 'y': saved with each record read, so that the score
        can compare the curves of arms T and L, ruling 4)."""
        rec = dict(n_points=int(len(self.x)), x_range=list(self.x_range), y_range=list(self.y_range),
                   sha256=self.sha256(), glomeruli=list(getattr(self, 'glomeruli', [])),
                   odors=list(getattr(self, 'odors', [])))
        if points:
            rec.update(x=[float(v) for v in self.x], y=[float(v) for v in self.y])
        return rec

    @classmethod
    def from_record(cls, rec: Mapping) -> 'Curve':
        """The curve from a record with its points (`record(points=True)`). KeyError where they were not saved."""
        return cls(np.asarray(rec['x'], dtype=float), np.asarray(rec['y'], dtype=float))


def curve_difference(a: Curve, b: Curve) -> float:
    """The largest |a - b| (Hz) over both curves' points (each curve flat past its ends)."""
    xs = np.union1d(a.x, b.x)
    return float(np.max(np.abs(a(xs) - b(xs))))


def curve_from(record: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str]) -> Curve:
    """The one curve from the record's table (`record_table`) and the base's own PN rates (glomeruli x odors, 'preset'
    reading) on `glomeruli` (those in both) and the record's odors the rates have: E135's `rank_assign` of the record
    onto the own rates there (exactly the own rates in the record's arrangement), kept as a `Curve`. RuntimeError where
    the two hold different numbers of finite entries (the rank rule needs them equal)."""
    E135 = _E135()
    gl = [g for g in glomeruli if g in record.index and g in own.index]
    od = [o for o in record.columns if o in own.columns]
    den = record.loc[gl, od].astype(float)
    ref = own.loc[gl, od].to_numpy(dtype=float).ravel()
    if int(np.isfinite(den.to_numpy()).sum()) != int(np.isfinite(ref).sum()):
        raise RuntimeError('the record and the own rates hold different numbers of entries')
    mapped = E135.rank_assign(den, ref)
    c = Curve(den.to_numpy().ravel(), mapped.to_numpy().ravel())
    c.glomeruli, c.odors = gl, od
    return c


def arm_t_table(curve: Curve, table: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str],
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm T's table of PN rates ('preset' reading): on `glomeruli` and the curve's odors a dendrite table (the
    record's or a window's) through the curve, every other entry the base's own rate; then held inside each PN's
    reachable rates as E135's arms are (`clip_table` at E135's CLIP_POLICY and margin, ruling 7), so the record's table
    is E135's rank-for-rank table entry for entry. Returns (the table, its record: the entries past the curve's ends,
    the clip's record, the set glomeruli and odors)."""
    E135 = _E135()
    gl = [g for g in glomeruli if g in own.index and g in table.index]
    od = [o for o in curve.odors if o in table.columns and o in own.columns]
    v = table.loc[gl, od].to_numpy(dtype=float)
    if not np.isfinite(v).all():
        raise RuntimeError('the dendrite table lacks entries on the set glomeruli and odors')
    out = own.copy().astype(float)
    out.loc[gl, od] = curve(v)
    out, crec = E135.clip_table(out, bounds, gl, od, E135.CLIP_POLICY)
    lo, hi = curve.x_range
    return out, dict(set_glomeruli=gl, set_odors=od, past_ends=ends_counts(lo, hi, v), clip=crec)


def line_levels(m: np.ndarray, a: float, b: float) -> Tuple[np.ndarray, np.ndarray]:
    """Early and late levels whose mean is `m`, with late = a x early - b (OPEN_POINTS 'levels'): early = (2 m + b) /
    (1 + a), late = a x early - b. The neutral line (1, 0) returns `m` in both."""
    m = np.asarray(m, dtype=float)
    e = (2 * m + float(b)) / (1 + float(a))
    return e, float(a) * e - float(b)


def arm_l_table(curve: Curve, own: pd.DataFrame, a: float, b: float, window: str,
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm L's table of a window ('record', 'early' or 'late'; 'preset' reading) on every glomerulus and odor of the
    base's own rates `own`: each own rate mapped back through the curve (`Curve.inverse`) as the windows' mean m, the
    window's level of the line (a, b) (`line_levels`; 'record' m itself) through the curve; an own rate outside the
    curve's range keeps the base's own rate in both windows (OPEN_POINTS 'outside'); an entry within OWN_TOL_HZ of its
    own rate is set to it and is not clipped, every other entry is held inside the PN's reachable rates by E135's
    `clip_table` (OPEN_POINTS 'clip'). Returns (the table, its record)."""
    E135 = _E135()
    if window not in WINDOWS:
        raise ValueError(f'{window=}')
    R = own.to_numpy(dtype=float)
    m = curve.inverse(R)
    inside = np.isfinite(m)
    e, l = line_levels(m, a, b)
    lv = m if window == 'record' else (e if window == 'early' else l)
    T = np.where(inside, curve(np.where(inside, lv, 0.0)), R)
    same = np.abs(T - R) <= OWN_TOL_HZ
    T = np.where(same, R, T)
    out = pd.DataFrame(T, index=own.index, columns=own.columns)
    moved = pd.DataFrame(np.where(same, np.nan, T), index=own.index, columns=own.columns)
    gl, od = [str(g) for g in own.index], [str(o) for o in own.columns]
    mv, crec = E135.clip_table(moved, bounds, gl, od, E135.CLIP_POLICY)
    out = out.where(~np.isfinite(mv.to_numpy()), mv)
    lo, hi = curve.x_range
    rt = np.where(inside, curve(np.where(inside, m, 0.0)), R)
    return out, dict(window=window, a=float(a), b=float(b), n=int(R.size), n_outside=int((~inside).sum()),
                     outside=[dict(glomerulus=gl[i], odor=od[j], rate=float(R[i, j]))
                              for i, j in zip(*np.nonzero(~inside))],
                     n_at_own=int(same.sum()), past_ends=ends_counts(lo, hi, lv[inside]), clip=crec,
                     roundtrip_max_abs_hz=float(np.max(np.abs(rt - R))) if R.size else 0.0)


# ---------------------------------------------------------------------------
# the read list and the lock's gate

def read_tag(arm: str, base: str, window: str, wiring: str) -> str:
    """'<arm>_<base>_<window>_megamat_<wiring>'."""
    return f'{arm}_{base}_{window}_megamat_{wiring}'


def record_arm(arm: str) -> str:
    """The arm whose record read an arm's windows are read against: arm L's for the shapes, else its own."""
    return 'L' if arm in SHAPES else arm


def planned_rows(stop: bool = False) -> List[dict]:
    """The read list in order (the entry's Design): Part I's identities, per wiring arm T's record read and arm L's
    neutral line at each base (6); step 1's arms, per wiring arm T at the fitted model and arm L at both bases, early
    and late (12); step 2's shapes at the fitted model, per wiring the scaling, the subtraction and the dose, early and
    late (12). With `stop` (step 0's stop rule) arm L and the shapes are not run: arm T's 6 reads alone, as a lead."""
    rows = []
    for w in WIRINGS:
        for a in ARMS:
            if a['step'] != '1' or (stop and a['arm'] != 'T'):
                continue
            rows.append(dict(part='I', arm=a['arm'], base=a['base'], route=a['route'],
                             line=None if a['route'] == 'e142' else 'neutral', window='record', wiring=w,
                             kind='identity'))
    for step in ('1', '2'):
        for w in WIRINGS:
            for a in ARMS:
                if a['step'] != step or (stop and a['arm'] != 'T'):
                    continue
                for win in ('early', 'late'):
                    rows.append(dict(part=step, arm=a['arm'], base=a['base'], route=a['route'], line=a['line'],
                                     window=win, wiring=w, kind='read'))
    for i, r in enumerate(rows):
        r['tag'] = read_tag(r['arm'], r['base'], r['window'], r['wiring'])
        r['record_tag'] = read_tag(record_arm(r['arm']), r['base'], 'record', r['wiring'])
        r['panel'] = PANEL
        r['order'] = i
    if len(rows) > READ_CAP:
        raise RuntimeError(f'{len(rows)} reads planned, the budget is {READ_CAP}')
    return rows


class LockNotFinal(PermissionError):
    """A model read ran before the committed lock is final."""


def require_lock_final(lock: Optional[Mapping] = None) -> dict:
    """The committed lock, final ('status' 'locked', its sha256 its contents', committed with no uncommitted change and
    the same bytes as the shared copy results/.../lock.json). LockNotFinal otherwise: every model read is refused under
    a draft. A lock given as a mapping is checked for its status and sha256 only."""
    given = lock is not None
    lock = _read_json(LOCK_COPY) if lock is None else dict(lock)
    if lock.get('status') != 'locked':
        raise LockNotFinal(f"{LOCK_COPY.name} is not final (status {lock.get('status')!r}): its open points await a "
                           "planner's ruling, and no model read is made before the lock")
    if lock.get('sha256') != lock_sha(lock):
        raise LockNotFinal("the lock's sha256 does not match its contents")
    if not given:
        if not _E196()._committed(LOCK_COPY):
            raise LockNotFinal(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
        shared = results_dir() / LOCK_NAME
        if not shared.exists() or shared.read_bytes() != LOCK_COPY.read_bytes():
            raise LockNotFinal(f'{shared} differs from the committed {LOCK_COPY.name}')
    return lock


def lock_line(lock: Mapping, line: str) -> Tuple[float, float]:
    """(a, b) of a line in the lock's step 0 ('neutral', 'line' or a shape)."""
    v = lock['step0']['shapes'][line]
    return float(v['a']), float(v['b'])


# ---------------------------------------------------------------------------
# the reads

def base_stage(built) -> Tuple[object, dict]:
    """A built model's PN stage as E135's port reads it (E135's `family_stage` on a Built: `PNStage.from_mp` with the
    build's glomeruli and odor labels in olfsysm's order), its input checked against the build's and the port against
    olfsysm's own layers (`check_identity`, on the build's variables). Returns (the stage, its record)."""
    E135 = _E135()
    mp, rv, _ = built.vars()
    names = E135.olfsysm_odor_names(built)
    gl = [str(g) for g in built.glomeruli]
    stage = E135.PNStage.from_mp(mp, gl, names)
    want = built.orn.copy()
    want.columns = E135.odor_labels(built.orn.columns)
    want.index = [str(i) for i in want.index]
    want = want.reindex(index=gl, columns=names).fillna(0.0)
    if not np.allclose(stage.delta.to_numpy(), want.to_numpy(dtype=float), atol=1e-12):
        raise RuntimeError("olfsysm's delta is not the build's input on its glomeruli")
    ident = stage.check_identity(mp, rv)
    return stage, dict(port=ident, pn_inhadd=float(stage.sp.pn_inhadd), pn_inhsc=float(stage.sp.pn_inhsc))


class _PatchedPN:
    """A context in which E134's `build_family` builds megamat with olfsysm's `pn_rates` beside the base's own kwargs
    (as E196's `_PatchedInput` gives an input), so that E196 step 2's read path builds the base's model with the arm's
    table and every other part as it is."""

    def __init__(self, pn_rates: pd.DataFrame):
        self.pn_rates = pn_rates

    def __enter__(self):
        from experiments import E134_population_baseline as B
        self.B, self.orig = B, B.build_family
        orig, rates = self.orig, self.pn_rates

        def build_family(label, panel, params=None, orn=None, extra_kws=None):
            if panel == PANEL:
                extra_kws = dict(extra_kws or {}, pn_rates=rates)
            return orig(label, panel, params, orn=orn, extra_kws=extra_kws)

        B.build_family = build_family
        return self

    def __exit__(self, *exc):
        self.B.build_family = self.orig
        return False


def run_t(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm T (E196's imposed arm's route, `run_imposed`, with the one curve in place of its rank for rank):
    E142's main arm on A1's own PN stage on the row's wiring at the parameters of E142's saved run there (E196's
    `e142_saved`: params and params_off, no new hold), on the megamat input of record, its PN stage given the row's
    dendrite table (the record's, `record_table`, or a window's, `window_table`) through the curve (`curve_from` on the
    stage's own rates, `arm_t_table`) by route 1's pn_rates on E135's 28 glomeruli, A1's normalization (E196's
    `imposed_kws`); built and run with every stage (E135's `_build` and `_run`), its PN rates checked against the table
    (E135's `run_pn_check`, strict, and `imposed_run_check`). A1's point must still be E142's saved run's. The record
    row is Part I's first identity: its table must equal E135's rank-for-rank table (`arm_table` 'imposed') of the
    record's table entry for entry (RuntimeError otherwise, before any simulation); its record carries the curve's
    points (`Curve.record(points=True)`, in the run's info). Refused before the lock is final."""
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final(lock)
    E196 = _E196()
    E142 = E196._E142()
    E135 = E142._e135()
    t0 = time.time()
    base, wiring, window = str(row['base']), str(row['wiring']), str(row['window'])
    if str(row['arm']) != 'T' or base != 'A1':
        raise ValueError(f"arm T is A1's, not {row['arm']} at {base}")
    arm = E196.e142_arm()
    saved = E196.e142_saved(wiring)
    info = dict(saved.info or {})
    pt = dict(info['a1_point'])
    if not E196._same_point(pt, E142.a1_point()):
        raise RuntimeError(f"A1's classed point is no longer the one of E142's {saved.tag}: {pt['z']}")
    ctx = E142.Step1(f'E204-{_host()}', a1=dict(info['a1']), identity=False, a1pt=pt)
    stage, srec = ctx.stage(arm.panel, wiring, arm.pn_stage)
    gl = [g for g in ctx.glomeruli if g in stage.glomeruli]
    od = [o for o in e135_odors() if o in stage.odors]
    wt = window_tables()
    rec_tab = record_table(wt, gl, od)
    own = stage.run(reading='preset')
    bounds = stage.rate_bounds()
    curve = curve_from(rec_tab, own, gl)
    den = rec_tab if window == 'record' else window_table(wt, window, gl, od)
    table, trec = arm_t_table(curve, den, own, gl, bounds)
    ident = None
    if window == 'record':
        ref, _, _ = E135.arm_table(E135.Arm(arm.panel, arm.table), stage, rec_tab, ctx.glomeruli,
                                   seed=E135.arm_seed(wiring), bounds=bounds)
        n = E196.table_differ(table, ref)
        ident = dict(table_differ_from_rank=n, table_max_abs_diff_from_rank=E196.table_max_abs_diff(table, ref))
        if n != 0:
            raise RuntimeError(f"{row['tag']}: the record's table through the curve is not E135's rank-for-rank table "
                               f"({n} entries differ)")
    set_od = list(trec['set_odors'])
    kw, _ = E135.arm_input(stage, table, gl, 1, set_odors=set_od)
    orn = E135.panel_orn(arm.panel)
    kws = E196.imposed_kws(wiring, pt, dict(pn_rates=E135.input_columns(kw['extra_kws']['pn_rates'], orn)))
    params = {k: float(v) for k, v in info['params'].items()}
    params_off = {k: float(v) for k, v in info['params_off'].items()}
    built = E135._build(arm.panel, wiring, params, None, kws)
    out = E135._run(arm.panel, wiring, built, params, params_off)
    pn = E135.run_pn_check(built, stage, table, gl, set_od, tol=E135.ROUTE1_TOL_HZ, strict=True)
    imp = E135.imposed_run_check(table, E135.e134_pn_rates(out['on']), gl, set_od)
    differ = {}
    for c in ('on', 'off'):
        d = [E142._n_differ(out[c][k], saved.conditions[c][k]) for k in ('spike_counts', 'responses')]
        differ[c] = -1 if min(d) < 0 else int(sum(d))
    rec = dict(arm='T', route="E142's main arm on A1's own PN stage at its saved run's parameters (E196's imposed arm)",
               e142_run=saved.tag, window=window, units=UNIT,
               dendrites=("the record's table (record_table)" if window == 'record' else f"window_table('{window}')"),
               dendrites_sha256=_frame_sha(den), table_sha256=_frame_sha(table),
               curve=curve.record(points=window == 'record'),
               record_sha256=_frame_sha(rec_tab), identity=ident, set_glomeruli=gl, set_odors=set_od,
               past_ends=trec['past_ends'], clip=trec['clip'], pn_check=pn, imposed_check=imp, a1_point=pt,
               pn_inhadd=srec.get('pn_inhadd'), pn_inhsc=srec.get('pn_inhsc'), port_identity=srec.get('port'),
               differ_from_e142=differ)
    return dict(out=out, built=built, params=params, params_off=params_off, start_run=saved, differ_from_start=differ,
                table=table, arm=rec, seconds=round(time.time() - t0, 1), peak_rss_gb=E195.M._e187()._peak_rss_gb())


def run_l(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm L or a shape (E196 step 2's read path, its `run_read`, with olfsysm's pn_rates): the base's start
    on megamat and the wiring (E195's `start_of`: its saved megamat parameters, no new hold), E191's `build_context`
    under one APL with the base's four unscaled APL weights (E183's `base_weights`), built once for its PN stage
    (`base_stage`: the base's own PN rates and reachable rates) and once more with the arm's table (`arm_l_table` on
    the one curve, `curve_from`, at the lock's line for the row, `lock_line`) as pn_rates on every glomerulus and odor
    (`_PatchedPN`), both conditions run at the start's APL-on and APL-off parameters with every stage saved (E134's
    `run_stages`), its PN rates checked against the table (E135's `run_pn_check`, strict). The neutral line's read is
    compared with the base's saved run ('differ_from_start'; where it differs, the record read is the arm's reference,
    named in Part I); its record carries the curve's points (`Curve.record(points=True)`, in the run's info). Refused
    before the lock is final."""
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final(lock)
    E135 = _E135()
    M_ = E195.M
    t0 = time.time()
    base, wiring, window, line = str(row['base']), str(row['wiring']), str(row['window']), str(row['line'])
    if (window == 'record') != (line == 'neutral'):
        raise ValueError(f"{row['tag']}: the record read is the neutral line's, and only it")
    a, b = lock_line(lock, line)
    with M_._family_module():
        p_base, start = E195.start_of(base, wiring, PANEL)
    poff = dict((start.info or {}).get('params_off') or dict(p_base, **M_._e161().APL_OFF))
    bw, W = M_._e183().base_weights(base, wiring)
    built0, _, _ = E195.N.build_context(base, wiring, PANEL, p_base, bw, W)
    stage, srec = base_stage(built0)
    del built0
    gc.collect()
    own = stage.run(reading='preset')
    bounds = stage.rate_bounds()
    gl = [g for g in e135_glomeruli() if g in stage.glomeruli]
    od = [o for o in e135_odors() if o in stage.odors]
    wt = window_tables()
    rec_tab = record_table(wt, gl, od)
    curve = curve_from(rec_tab, own, gl)
    table, trec = arm_l_table(curve, own, a, b, window, bounds)
    orn = B.panel_input(PANEL)
    pn_rates = E135.input_columns(E135.route1_pn_rates(table, stage.glomeruli), orn)
    with _PatchedPN(pn_rates):
        built, _, _ = E195.N.build_context(base, wiring, PANEL, p_base, bw, W)
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p_base, poff)
    pn = E135.run_pn_check(built, stage, table, stage.glomeruli, None, tol=E135.ROUTE1_TOL_HZ, strict=True)
    differ = {c: int(B._differ(out[c]['spike_counts'], start.conditions[c]['spike_counts']) +
                     B._differ(out[c]['responses'], start.conditions[c]['responses'])) for c in ('on', 'off')}
    rec = dict(arm=str(row['arm']), route="E196 step 2's read path at the base's saved megamat parameters, pn_rates "
               "on every glomerulus", base=base, line=line, a=a, b=b, window=window, units=UNIT,
               start_run=start.tag, table_sha256=_frame_sha(table), own_sha256=_frame_sha(own),
               curve=curve.record(points=window == 'record'),
               record_sha256=_frame_sha(rec_tab), n_outside=trec['n_outside'], outside=trec['outside'],
               n_at_own=trec['n_at_own'], past_ends=trec['past_ends'], clip=trec['clip'],
               roundtrip_max_abs_hz=trec['roundtrip_max_abs_hz'], pn_check=pn, stage=srec, differ_from_start=differ)
    return dict(out=out, built=built, params=p_base, params_off=poff, start_run=start, differ_from_start=differ,
                table=table, arm=rec, seconds=round(time.time() - t0, 1), peak_rss_gb=M_._e187()._peak_rss_gb())


def run_row(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read by its route: arm T's (`run_t`) or arm L's and the shapes' (`run_l`)."""
    return run_t(row, lock) if str(row['route']) == 'e142' else run_l(row, lock)


def reads_table() -> pd.DataFrame:
    fs = sorted(results_dir().glob('reads_*.csv'))
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat([pd.read_csv(f, float_precision='round_trip') for f in fs], ignore_index=True)


def read_list() -> pd.DataFrame:
    p = results_dir() / 'read_list.csv'
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag', 'order'])


def save_read(row: Mapping, rr: Mapping, lane: str) -> dict:
    """A read's run in read_dirs with its table of PN rates (E135's `save_point`: <tag>_pn_table.parquet and
    stage_readings' step-3 layout), its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance and the
    arm's record) in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    tag = str(row['tag'])
    built = rr['built']
    arm = rr['arm']
    hold = (f"none: the parameters of E142's saved run {rr['start_run'].tag}" if row['route'] == 'e142' else
            "none: the base's saved megamat parameters")
    info = _jsonable(dict(model=str(row['base']), reading='read', experiment=EXPERIMENT, tag=tag, arm=row['arm'],
                          part=str(row['part']), line=row.get('line'), wiring=row['wiring'], panel=PANEL,
                          window=row['window'], route=row['route'], params=rr['params'], params_off=rr['params_off'],
                          start_run=rr['start_run'].tag, host=_host(), lane=lane, time=_now(), hold=hold,
                          arm_record=arm))
    _E135().save_point(tag, rr['out'], built, info, rr['table'], dirs=read_dirs())
    clip = arm.get('clip') or {}
    ends = arm.get('past_ends') or {}
    rec = dict(tag=tag, part=str(row['part']), arm=row['arm'], base=row['base'], line=row.get('line'),
               window=row['window'], wiring=row['wiring'], kind=row['kind'], route=row['route'],
               **{f'differ_{c}': v for c, v in rr['differ_from_start'].items()},
               **{f'rate_{c}': float((rr['out'][c]['responses'].to_numpy(dtype=float) > 0.5).mean())
                  for c in ('on', 'off')},
               curve_sha256=arm['curve']['sha256'], curve_points_saved='x' in arm['curve'],
               table_sha256=arm['table_sha256'], clip_n_clipped=clip.get('n_clipped'), n_outside=arm.get('n_outside'),
               past_ends_below=ends.get('below'), past_ends_above=ends.get('above'), past_ends_n=ends.get('n'),
               n_at_own=arm.get('n_at_own'),
               table_differ_from_rank=(arm.get('identity') or {}).get('table_differ_from_rank'),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               **_commits())
    F._append_row(results_dir() / f'reads_{_host()}_{lane}.csv', rec)
    pp = results_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(pp) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(params=rr['params'], params_off=rr['params_off'],
                               model=H.model_provenance(orn_deltas=built.orn), arm=_jsonable(arm))
    _write_json(pp, prov)
    return rec


def part_plan(log=print) -> pd.DataFrame:
    """Writes read_list.csv from the final lock's read list (no simulation). Refused before the lock is final."""
    lock = require_lock_final()
    rl = pd.DataFrame(lock['reads'])
    _write_csv(rl, 'read_list.csv')
    log(f'E204 read list: {len(rl)} reads (stop rule {lock["step0"]["stop"]["stop"]})')
    return rl


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open)."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cl = results_dir() / 'claims'
    rl['state'] = ['done' if t in done else 'claimed' if (cl / str(t)).exists() else 'open' for t in rl.tag]
    log(rl[['order', 'tag', 'kind', 'state']].to_string(index=False))
    return rl


def identity_state() -> Optional[bool]:
    """Part I's verdict as identity.json holds it: True (passed), False (failed: (z)) or None (not yet written)."""
    p = results_dir() / 'identity.json'
    if not p.exists():
        return None
    return bool(_read_json(p).get('ok'))


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print, wait_s: float = WAIT_S,
              wait_max_s: float = WAIT_MAX_S) -> int:
    """A lane of the read list in its order (E196's `part_read`: claims by mkdir of results/.../claims/<tag>/, skipping
    what is done or claimed elsewhere; `reverse` from the other end; exit EXIT_RESTART once the memory passes
    `max_rss_gb` after a read). Part I's identities run first; steps 1 and 2 wait for Part I's verdict (identity.json,
    written by the lane that finds Part I done, `part_identity`): a failed identity stops every lane (outcome (z)),
    and a lane whose only open rows wait on Part I running elsewhere polls every `wait_s` seconds (up to `wait_max_s`).
    A failed read releases its claim and stops the lane. Refused before the lock is final."""
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final()
    n, tried, wait_from = 0, set(), None
    while True:
        rl = read_list().sort_values('order')
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done]
        if not rows:
            break
        part1_open = [r for r in rows if str(r['part']) == 'I']
        state = identity_state()
        if not part1_open and state is None:
            state = bool(part_identity(log=log).get('ok'))
        if state is False:
            log(f'E204 lane {lane}: Part I failed (outcome (z)): steps 1 and 2 are not run')
            break
        if reverse:
            rows = rows[::-1]
        ready = [r for r in rows if str(r['tag']) not in tried and
                 (str(r['part']) == 'I' or (state is True and str(r['record_tag']) in done))]
        if not ready:
            wait_from = time.monotonic() if wait_from is None else wait_from
            if part1_open and time.monotonic() - wait_from < wait_max_s:
                time.sleep(max(float(wait_s), 0.01))
                tried.clear()
                continue
            break
        row = ready[0]
        tried.add(str(row['tag']))
        if not B.claim(str(row['tag']), lane, reclaim, root=results_dir()):
            log(f"E204 {row['tag']}: claimed by another process, skipped")
            continue
        try:
            rr = run_row(row, lock)
            out = save_read(row, rr, lane)
            log(f"E204 {row['tag']}: {out['seconds']:.0f} s, rate on {out['rate_on']:.4f} / off {out['rate_off']:.4f}, "
                f"differ from its start {rr['differ_from_start']}")
            del rr
            gc.collect()
            n += 1
            wait_from = None
        except BaseException:
            B.release(str(row['tag']), root=results_dir())
            raise
        if max_rss_gb and E195.M.rss_gb() > float(max_rss_gb):
            log(f'E204 lane {lane}: memory above {max_rss_gb} GB: exit {EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E204 lane {lane}: {n} reads made, {_now()}')
    return n


# ---------------------------------------------------------------------------
# the readers, the classes and the letter

def load_run(tag: str):
    from kcq import stage_readings as R
    return R.load_step3_run(tag, dirs=read_dirs())


def windows_reading(run, wiring: str, flies) -> Dict[str, dict]:
    """A combined run's boutons and claws by E196 step 2's reader: per stage E179's `model_windows` (the curve set on
    the record read's window against the flies) and `model_index`: responders kept late over early ('kept'), the form
    index ('index'), the windows' response rates ('early', 'late') and whether they keep the same regions. Where they
    do not ('regions_same' False), neither kept nor the index is read (NaN; ruling 13); the rates stay beside."""
    E179 = _E179()
    wi = E179.WIRINGS.index(wiring)
    out = {}
    for st in STAGES:
        mw = E179.model_windows(run, st, wi, flies)
        same = bool(mw['regions_same'])
        mi = E179.model_index(mw) if same else dict(index=np.nan, status='not read: the windows keep different regions')
        out[st] = dict(kept=float(mw['ratio']) if same else float('nan'), index=float(mi['index']),
                       status=mi.get('status'), early=float(mw['rate'][E179.EARLY]),
                       late=float(mw['rate'][E179.LATE]), regions_same=same)
    return out


def arm_reading(key: str, flies) -> Dict[str, Dict[str, dict]]:
    """An arm's reading on each wiring: its record, early and late reads as one run (E196's `combined_run`) read by
    `windows_reading`, and beside ('record') the record read's own response rate through its own curve (the record
    read in all three places: the placement table's denominator, ruling 14). `key` '<arm>_<base>'."""
    arm, base = key.split('_', 1)
    E196 = _E196()
    out = {}
    for w in WIRINGS:
        rec = load_run(read_tag(record_arm(arm), base, 'record', w))
        early, late = (load_run(read_tag(arm, base, win, w)) for win in ('early', 'late'))
        out[w] = windows_reading(E196.combined_run(rec, early, late), w, flies)
        own = windows_reading(E196.combined_run(rec, rec, rec), w, flies)
        for st in STAGES:
            out[w][st]['record'] = own[st]['early']
    return out


def arm_class(model: Mapping[str, Mapping[str, Mapping[str, float]]],
              flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM, base_value: float = BASE_VALUE) -> dict:
    """An arm's class (OPEN_POINTS 'classes', ruling 15): `model` per wiring and stage the responders kept ('kept'),
    the index ('index') and whether the windows keep the same regions ('regions_same', default True). Per wiring:
    'read' (the same regions at both stages; ruling 13: a wiring that is not read has no flags, and the arm's class is
    'not_read', the wiring named); 'makes' (kept inside the flies' interval at both stages with the index over 1);
    'part' (kept a third of the way or more from `base_value` to the flies' at both stages); 'boutons_third' and
    'claws_third' (a third of the way or more at that stage: kept 0.893 or less at the boutons, 0.835 or less at the
    claws); 'boutons' and 'claws' (inside the interval with the index over 1, information); 'not_carry' (the boutons
    keep KEPT_NOT_CARRY or more). The class, the first that holds: 'not_read'; 'makes' on every wiring; 'part' on every
    wiring; 'boutons_alone' (the boutons a third of the way or more on every wiring, where 'a part' fails at the claws,
    over 0.835 on a wiring); 'not_carry' on every wiring; 'near_tie' where the wirings differ on the boutons' third or
    on 'not_carry' (ruling 15's near-tie test: by then the boutons are not a third of the way on both); else 'none'
    (the boutons between 0.893 and 0.90 on both wirings: no class)."""
    per = {}
    for w, by in model.items():
        read = all(bool(by[st].get('regions_same', True)) for st in flies)
        f = {}
        for st, fl in flies.items():
            k, ix = float(by[st]['kept']), float(by[st].get('index', np.nan))
            gap = base_value - fl['late_over_early']
            f[st] = dict(inside=bool(read and np.isfinite(k) and fl['lo'] <= k <= fl['hi'] and np.isfinite(ix)
                                     and ix > 1),
                         third=bool(read and np.isfinite(k) and gap != 0 and (base_value - k) / gap >= PART_SHARE))
        kb = float(by['pn_bouton']['kept'])
        per[w] = dict(read=read, makes=all(f[s]['inside'] for s in flies), part=all(f[s]['third'] for s in flies),
                      boutons_third=f['pn_bouton']['third'], claws_third=f['kc_claw']['third'],
                      boutons=f['pn_bouton']['inside'], claws=f['kc_claw']['inside'],
                      not_carry=bool(read and np.isfinite(kb) and kb >= KEPT_NOT_CARRY))
    ws = list(per)
    every = lambda k: bool(ws) and all(per[w][k] for w in ws)
    not_read = [w for w in ws if not per[w]['read']]
    if not_read:
        cls = 'not_read'
    elif every('makes'):
        cls = 'makes'
    elif every('part'):
        cls = 'part'
    elif every('boutons_third') and not every('claws_third'):
        cls = 'boutons_alone'
    elif every('not_carry'):
        cls = 'not_carry'
    elif any(len({per[w][k] for w in ws}) > 1 for k in ('boutons_third', 'not_carry')):
        cls = 'near_tie'
    else:
        cls = 'none'
    return dict(cls=cls, letter=LETTER_OF_CLASS[cls], words=CLASS_WORDS[cls], per_wiring=per, base_value=base_value,
                not_read=not_read)


def index_over_1(model: Mapping[str, Mapping[str, Mapping[str, float]]]) -> bool:
    """Whether the index is over 1 at both stages on every wiring (OPEN_POINTS 'shape_matters')."""
    return bool(model) and all(np.isfinite(float(by[st]['index'])) and float(by[st]['index']) > 1
                               for by in model.values() for st in STAGES)


def shape_matters(models: Mapping[str, Mapping]) -> dict:
    """(d) beside: the line (arm L at the fitted model) or the subtraction gives an index over 1 at both stages on both
    wirings where the scaling does not (`index_over_1`); not given where the scaling or both others are not read."""
    have = {k: index_over_1(models[k]) for k in ('L_A1', 'subtraction_A1', 'scaling_A1') if k in models}
    if 'scaling_A1' not in have or not ({'L_A1', 'subtraction_A1'} & set(have)):
        return dict(d=False, read=False, index_over_1=have)
    d = (have.get('L_A1', False) or have.get('subtraction_A1', False)) and not have['scaling_A1']
    return dict(d=bool(d), read=True, index_over_1=have)


def nearer_late(errors: Mapping[str, Mapping[str, Mapping[str, Mapping[str, float]]]],
                spreads: Mapping[str, float] = SPREADS) -> dict:
    """"Nearer late" for one arm (OPEN_POINTS 'nearer_late'): `errors` per half, wiring and stage {'record', 'late'}:
    the record read's and the late read's error against the late window's flies of the half. True where the late read's
    error lies under the record read's by more than the stage's spread at both stages, on both wirings, against both
    halves."""
    cells = {}
    for h, by_w in errors.items():
        for w, by_st in by_w.items():
            for st, v in by_st.items():
                cells[f'{h}/{w}/{st}'] = float(v['record']) - float(v['late']) > float(spreads[st])
    return dict(nearer=bool(cells) and all(cells.values()), cells=cells)


def window_errors(key: str, half: Optional[str], window: str,
                  reads: Mapping[str, object]) -> Dict[str, Dict[str, float]]:
    """The boutons' and claws' error of `reads` ({wiring: run}) against a window's flies of a half (E173's reader: its
    `flies_for` and E136's `StageLoss` under strength by odor, curve, noise and criterion from the half's flies of the
    window); per wiring and stage."""
    from kcq import stage_readings as R
    E173 = _E173()
    fl = E173.flies_for(window, half, STAGES, 'measure', 'stage')
    sc = E173._E136().StageLoss(tuple(STAGES), fl, R.require_lock(), split=False)(dict(reads))
    return {w: {st: float(sc[f'{st}_error_{w}']) for st in STAGES} for w in reads}


def arm_window_errors(key: str) -> Tuple[pd.DataFrame, dict]:
    """An arm's boutons and claws in the early and the late window against that window's flies, on each half and all
    flies (`window_errors`), the arm's record read beside, and the change from it; and "nearer late" (`nearer_late`).
    Returns (rows, the nearer-late record)."""
    arm, base = key.split('_', 1)
    rows, late_err = [], {}
    rec = {w: load_run(read_tag(record_arm(arm), base, 'record', w)) for w in WIRINGS}
    for window in ('early', 'late'):
        reads = {w: load_run(read_tag(arm, base, window, w)) for w in WIRINGS}
        for half in (None, *HALVES):
            er = window_errors(key, half, window, rec)
            ew = window_errors(key, half, window, reads)
            for w in WIRINGS:
                for st in STAGES:
                    rows.append(dict(key=key, window=window, half='all' if half is None else half, wiring=w, stage=st,
                                     record=er[w][st], read=ew[w][st], change=ew[w][st] - er[w][st]))
                    if window == 'late' and half is not None:
                        late_err.setdefault(half, {}).setdefault(w, {})[st] = dict(record=er[w][st], late=ew[w][st])
    return pd.DataFrame(rows), nearer_late(late_err)


def e205_gate(letter: Optional[str], complete: bool) -> str:
    """E205's gate on this side (E205_GATE_WORDS; ruling 16): 'pending' until `complete` (every listed read done, or
    Part I failed), then 'not met' with (z) or (c) and 'met' otherwise ((a), (b) or a near-tie with no letter)."""
    if not complete:
        return 'pending'
    return 'not met' if letter in ('z', 'c') else 'met'


def outcome(identity_ok: bool, stop: bool, classes: Mapping[str, Mapping], d: Optional[Mapping] = None,
            e: Optional[Mapping[str, bool]] = None, complete: bool = True,
            named: Optional[Sequence[str]] = None) -> dict:
    """The letter (OPEN_POINTS 'letter', ruling 16), at the fitted model, each arm on both wirings: (z) where Part I
    fails; with the stop rule, arm T's class alone, as a lead, and no letter; else (a) where both arms make the fall
    (arms T and L at A1 both 'makes'); (b) where both carry a part or more (each 'makes', 'part' or 'boutons_alone',
    CARRIES) and are not both 'makes'; (c) where both do not carry; else no letter, a near-tie named with each arm's
    class. Beside: the family's arm L named where its class differs from arm L's at A1 (turning nothing); `named` (the
    score's other differences, e.g. the curves of ruling 4); 'arm_L_not_carry' (ARM_L_FLAG_WORDS: a near-tie in which
    arm L at A1 does not carry on both wirings, said so in the Status and in chat); (d) and (e) ((e) from step 1's
    arms, the shapes named); 'e205_gate' (`e205_gate`, with `complete`)."""
    if not identity_ok:
        return dict(letter='z', text=OUTCOMES['z'], beside=[], lead=False, named=list(named or []),
                    arm_L_not_carry=False, e205_gate=e205_gate('z', complete))
    beside, named = [], list(named or [])
    if d and d.get('d'):
        beside.append('d')
    if e and any(e.get(k) for k in STEP1_KEYS):
        beside.append('e')
    e_named = sorted(k for k, v in (e or {}).items() if v)
    t = classes.get('T_A1') or {}
    l_ = classes.get('L_A1') or {}
    if stop:
        return dict(letter=None, lead=True, text=LEAD_WORDS, lead_class=t.get('cls'), beside=beside,
                    beside_text=[OUTCOMES[b] for b in beside], e_named=e_named, named=named, arm_L_not_carry=False,
                    e205_gate=e205_gate(None, complete))
    ct, cl = t.get('cls'), l_.get('cls')
    if ct == cl == 'makes':
        letter = 'a'
    elif ct in CARRIES and cl in CARRIES:
        letter = 'b'
    elif ct == cl == 'not_carry':
        letter = 'c'
    else:
        letter = None
    if letter:
        text = OUTCOMES[letter]
    else:
        text = f"no letter, a near-tie: arm T {ct}, arm L {cl} (ruling 16: named with each arm's class)"
        named.insert(0, f'a near-tie: arm T {ct}, arm L {cl}')
    l_flag = bool(letter is None and cl == 'not_carry')
    fam = (classes.get('L_F') or {}).get('cls')
    if fam is not None and fam != cl:
        named.append(f"the family's arm L is {fam} (beside, turning nothing)")
    follows = [FOLLOWS[letter if letter in FOLLOWS else 'near_tie']] + ([FOLLOWS['e']] if 'e' in beside else [])
    follows.append(FOLLOWS['either'])
    return dict(letter=letter, lead=False, text=text, named=named, beside=beside,
                beside_text=[OUTCOMES[b] for b in beside], e_named=e_named, arm_classes=dict(T=ct, L=cl),
                arm_L_not_carry=l_flag, arm_L_not_carry_words=ARM_L_FLAG_WORDS if l_flag else None,
                follows=follows, e205_gate=e205_gate(letter, complete))


def part_identity(log=print) -> dict:
    """Part I's verdict (identity.json; OPEN_POINTS 'part_I', ruling 12): per wiring, arm T's record read (its table was
    checked against E135's rank-for-rank table before it ran, `run_t`) read as a window of E196's imposed arm's record
    read (E142's saved run): `windows_reading` of E196's `combined_run(saved, ours, ours)`, so that arm T's record read
    goes through the curve, noise and criterion set on the saved read, with the regions the same; its boutons' and
    claws' response rate within the stage's spread (0.015, 0.017, as response rates) of the saved read's own
    (`combined_run(saved, saved, saved)`); beside, its value through its own curve (`combined_run(ours, ours, ours)`,
    the draft's reading) and the KC somata's response rates. Per base and wiring, arm L's neutral line against the
    base's saved run (exact: 0 entries of spike counts and responses differ in either condition), else the record read
    is the arm's reference and is named so. 'ok' (no (z)) where arm T's identity holds on both wirings."""
    from kcq import stage_readings as R
    lock = require_lock_final()
    E196 = _E196()
    flies = R.FlyCache()
    reads = reads_table().drop_duplicates('tag', keep='last').set_index('tag')
    rows = [r for r in lock['reads'] if str(r['part']) == 'I']
    t_rec, l_rec = {}, {}
    for r in rows:
        tag, w = r['tag'], r['wiring']
        if r['arm'] == 'T':
            run = load_run(tag)
            ref = R.load_step3_run(E196_IMPOSED_RECORD.format(wiring=w), dirs=E196.read_dirs())
            ours = windows_reading(E196.combined_run(ref, run, run), w, flies)
            theirs = windows_reading(E196.combined_run(ref, ref, ref), w, flies)
            own = windows_reading(E196.combined_run(run, run, run), w, flies)
            st = {s: dict(ours=ours[s]['early'], theirs=theirs[s]['early'], own_curve=own[s]['early'],
                          regions_same=bool(ours[s]['regions_same']), diff=abs(ours[s]['early'] - theirs[s]['early']),
                          tol=SPREADS[s]) for s in STAGES}
            for v in st.values():
                v['ok'] = bool(v['regions_same'] and v['diff'] <= v['tol'])
            rr = reads.loc[tag]
            td = rr.get('table_differ_from_rank', np.nan)
            table_ok = bool(pd.notna(td) and int(td) == 0)
            somata = {c: dict(ours=float(rr[f'rate_{c}']),
                              theirs=float((ref.conditions[c]['responses'].to_numpy(dtype=float) > 0.5).mean()))
                      for c in ('on', 'off')}
            t_rec[w] = dict(tag=tag, reference=ref.tag, table_rank_identity=table_ok, stages=st, somata=somata,
                            curve=("the saved imposed read's (ruling 12): arm T's record read read as a window of "
                                   "it; 'own_curve' beside, through arm T's own curve"),
                            ok=bool(table_ok and all(v['ok'] for v in st.values())))
        else:
            rr = reads.loc[tag]
            d = {c: int(rr[f'differ_{c}']) for c in ('on', 'off')}
            exact = all(v == 0 for v in d.values())
            l_rec.setdefault(r['base'], {})[w] = dict(
                tag=tag, differ=d, returns_saved_run=exact,
                reference=('the base\'s saved run' if exact else f'{tag} (route 1 does not return the base\'s saved '
                                                                  'run: the arm\'s record read is its reference)'))
    ok = bool(t_rec) and all(v['ok'] for v in t_rec.values())
    rec = dict(lock_sha256=lock.get('sha256'), ok=ok, letter=None if ok else 'z', T=t_rec, L=l_rec, host=_host(),
               time=_now(), commits=_commits())
    _write_json(results_dir() / 'identity.json', rec)
    log(f"E204 Part I: {'passed' if ok else 'failed (z)'}; arm L's neutral line returns the saved run: "
        f"{ {b: {w: v['returns_saved_run'] for w, v in x.items()} for b, x in l_rec.items()} }")
    return rec


ARM_ROUTE: Dict[str, str] = {f"{a['arm']}_{a['base']}": a['route'] for a in ARMS}


def key_tags(key: str, wiring: str) -> Dict[str, str]:
    """An arm's three reads on a wiring ({'record', 'early', 'late'}: tag), its record read arm L's for the shapes."""
    arm, base = key.split('_', 1)
    return {win: read_tag(record_arm(arm) if win == 'record' else arm, base, win, wiring) for win in WINDOWS}


def curve_checks(reads: pd.DataFrame, keys: Sequence[str]) -> Dict[str, dict]:
    """Ruling 4 within an arm: per key and wiring whether the curves of its record, early and late reads are equal
    (their 'curve_sha256' in the reads' rows, `reads` indexed by tag); 'equal' where they are on every wiring, else the
    arm is not scored."""
    out = {}
    for k in keys:
        by = {}
        for w in WIRINGS:
            sh = {win: (str(reads.loc[t, 'curve_sha256']) if t in reads.index and 'curve_sha256' in reads.columns
                        and pd.notna(reads.loc[t, 'curve_sha256']) else None)
                  for win, t in key_tags(k, w).items()}
            by[w] = dict(sha256=sh, equal=bool(None not in sh.values() and len(set(sh.values())) == 1))
        out[k] = dict(per_wiring=by, equal=all(v['equal'] for v in by.values()))
    return out


def curves_t_vs_l() -> Dict[str, dict]:
    """Ruling 4 between the arms: per wiring arm T's curve against arm L's at the fitted model (the points saved with
    their record reads, in each run's info 'arm_record'): the largest difference over both curves' points
    (`curve_difference`), 'same' where it is within OWN_TOL_HZ, else named as one more difference between the arms,
    turning nothing; 'same' None where a record read or its points are not on hand."""
    out = {}
    for w in WIRINGS:
        try:
            cs = [Curve.from_record(load_run(read_tag(a, 'A1', 'record', w)).info['arm_record']['curve'])
                  for a in ('T', 'L')]
        except (FileNotFoundError, KeyError, TypeError) as ex:
            out[w] = dict(max_abs_hz=None, same=None, why=f'not on hand: {ex!r}')
            continue
        dmax = curve_difference(*cs)
        out[w] = dict(max_abs_hz=dmax, same=bool(dmax <= OWN_TOL_HZ), tol_hz=OWN_TOL_HZ,
                      n_points=dict(T=int(len(cs[0].x)), L=int(len(cs[1].x))))
    return out


def pn_mean_28(tag: str) -> float:
    """A read's mean PN rate (Hz) on E135's 28 glomeruli and megamat's 17 odors, from its table of PN rates
    (<tag>_pn_table.parquet in read_dirs: the rates given by pn_rates, which its run returns within E135's
    ROUTE1_TOL_HZ, checked by run_pn_check)."""
    d = next((Path(x) for x in read_dirs() if (Path(x) / f'{tag}_pn_table.parquet').exists()), None)
    if d is None:
        raise FileNotFoundError(f'{tag}_pn_table.parquet not in {[str(x) for x in read_dirs()]}')
    t = pd.read_parquet(d / f'{tag}_pn_table.parquet')
    t.index = [str(i) for i in t.index]
    t.columns = [str(c) for c in t.columns]
    gl = [g for g in e135_glomeruli() if g in t.index]
    od = [o for o in e135_odors() if o in t.columns]
    return float(t.loc[gl, od].to_numpy(dtype=float).mean())


def placement_rows(key: str, model: Mapping[str, Mapping[str, Mapping[str, float]]], reads: pd.DataFrame,
                   pn_mean=None) -> List[dict]:
    """Ruling 14's placement table for one arm, at no extra read: per wiring and measure its record, early and late
    values and each window over the arm's record read ('early_over_record', 'late_over_record'; 'late_over_early'
    beside). The measures: the mean PN rate on E135's 28 glomeruli (`pn_mean`, default `pn_mean_28`); the response
    rates at the boutons and the claws (`arm_reading`'s: the record read's through its own curve, the windows' through
    the record read's); the somata's response rate with APL on (the reads' 'rate_on', `reads` indexed by tag). Each row
    names the arm's route (ruling 11), and arm T's states ruling 2's cause (D3_WORDS)."""
    pn_mean = pn_mean_28 if pn_mean is None else pn_mean
    arm, base = key.split('_', 1)
    rows = []
    for w in WIRINGS:
        tags = key_tags(key, w)
        vals = {'pn_rate_28': {win: pn_mean(t) for win, t in tags.items()}}
        for st in STAGES:
            vals[st] = {win: float(model[w][st][win]) for win in WINDOWS}
        vals['kc_soma'] = {win: float(reads.loc[t, 'rate_on']) for win, t in tags.items()}
        for meas, v in vals.items():
            r, e, l = v['record'], v['early'], v['late']
            rows.append(dict(key=key, arm=arm, base=base, route=ROUTE_WORDS[ARM_ROUTE[key]], wiring=w, measure=meas,
                             record=r, early=e, late=l, early_over_record=e / r if r else float('nan'),
                             late_over_record=l / r if r else float('nan'),
                             late_over_early=l / e if e else float('nan'), note=D3_WORDS if arm == 'T' else ''))
    return rows


def read_counts(key: str, reads: pd.DataFrame) -> Dict[str, Dict[str, dict]]:
    """Ruling 6: the clip and past-ends counts of an arm's reads (the reads' rows, `reads` indexed by tag), per wiring
    and window, beside its class (None where a read or a column is not on hand)."""
    cols = ('clip_n_clipped', 'past_ends_below', 'past_ends_above', 'n_outside')
    out = {}
    for w in WIRINGS:
        out[w] = {}
        for win, t in key_tags(key, w).items():
            r = reads.loc[t] if t in reads.index else None
            out[w][win] = {c: (None if r is None or c not in r.index or pd.isna(r[c]) else int(r[c])) for c in cols}
    return out


def part_score(log=print) -> dict:
    """The arms' readings (score.csv), their windows' errors (window_errors.csv), the placement table (placement.csv,
    ruling 14), classes with the clip and past-ends counts beside (ruling 6), the curve checks (ruling 4), (d), (e),
    the letter (ruling 16) and E205's gate (classes.json: 'outcome' 'letter', 'e205_gate' 'met', 'not met' or 'pending'
    until every listed read is done or Part I failed, and 'arm_L_not_carry'), from the reads listed and done. An arm
    whose three reads' curves differ on a wiring is not scored (named); arm T's curve against arm L's at the fitted
    model is named where it differs by more than OWN_TOL_HZ, turning nothing. Every table that sets the arms side by
    side names each arm's route (ruling 11). Refused before the lock is final or Part I's verdict."""
    from kcq import stage_readings as R
    lock = require_lock_final()
    ident = _read_json(results_dir() / 'identity.json')
    if not ident:
        raise RuntimeError('Part I has no verdict yet (identity.json)')
    stop = bool(lock['step0']['stop']['stop'])
    flies = R.FlyCache()
    reads = reads_table().drop_duplicates('tag', keep='last')
    reads = reads.assign(tag=reads['tag'].astype(str)).set_index('tag')
    done = set(reads.index)
    keys = [k for k in (*STEP1_KEYS, *STEP2_KEYS) if all(t in done for w in WIRINGS for t in key_tags(k, w).values())]
    checks = curve_checks(reads, keys)
    models, classes, rows, errs, near, place, named = {}, {}, [], [], {}, [], []
    tl: Dict[str, dict] = {}
    if ident.get('ok'):
        for k in keys:
            route = ROUTE_WORDS[ARM_ROUTE[k]]
            if not checks[k]['equal']:
                classes[k] = dict(cls='not_scored', letter=None, words=CLASS_WORDS['not_scored'], curves=checks[k],
                                  route=route)
                named.append(f"{k} not scored: the curves of its reads differ (ruling 4)")
                continue
            models[k] = arm_reading(k, flies)
            classes[k] = dict(arm_class(models[k]), counts=read_counts(k, reads), route=route)
            if classes[k]['not_read']:
                named.append(f"{k} not read on {', '.join(classes[k]['not_read'])}: its reads keep different regions "
                             "(ruling 13)")
            for w, by in models[k].items():
                for st, v in by.items():
                    rows.append(dict(key=k, route=route, wiring=w, stage=st, **v))
            place.extend(placement_rows(k, models[k], reads))
            t, nl = arm_window_errors(k)
            errs.append(t.assign(route=route))
            near[k] = nl
        tl = curves_t_vs_l()
        for w, v in tl.items():
            if v.get('same') is False:
                named.append(f"arm T's and arm L's curves at the fitted model differ by up to {v['max_abs_hz']:.3g} Hz "
                             f"on {w} (ruling 4: one more difference between the arms, turning nothing)")
    listed = {str(r['tag']) for r in lock['reads']}
    complete = bool((not ident.get('ok')) or listed <= done)
    d = shape_matters(models)
    oc = outcome(bool(ident.get('ok')), stop, classes, d, {k: v['nearer'] for k, v in near.items()},
                 complete=complete, named=named)
    _write_csv(pd.DataFrame(rows), 'score.csv')
    if errs:
        _write_csv(pd.concat(errs, ignore_index=True), 'window_errors.csv')
    if place:
        _write_csv(pd.DataFrame(place), 'placement.csv')
    rec = dict(lock_sha256=lock.get('sha256'), stop=stop, keys=keys, classes=classes, shape_matters=d,
               nearer_late=near, outcome=oc, e205_gate=oc['e205_gate'], e205_gate_words=E205_GATE_WORDS,
               arm_L_not_carry=oc['arm_L_not_carry'], curves=dict(within=checks, T_vs_L_A1=tl), placement=place,
               routes=ROUTE_WORDS, d3=D3_WORDS, identity_ok=bool(ident.get('ok')), complete=complete,
               n_listed=len(listed), n_done=len(listed & done), host=_host(), time=_now(), commits=_commits())
    _write_json(results_dir() / 'classes.json', rec)
    log(f"E204 letter {oc.get('letter')} {oc.get('beside')}, E205's gate {oc['e205_gate']}: {oc['text']}")
    return rec


# ---------------------------------------------------------------------------
# the lock: a draft until a planner rules on its open points

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='unit',
         point="'the record's dendrite table in the windows' unit'; 'late = a x early - b' (the planner's probe gave "
               "the line in dF/F)",
         proposed=("the windows' unit is E196's window tables' single-sample noise unit (the columns early, late and "
                   "lab: each ROI's single-volume pre-odor SD), the unit E196's imposed arm read the windows' dendrite "
                   "tables in; the line, r and the stop rule are read in that unit, so that the line acts on the "
                   "curve's own values; in dF/F beside (step 0's by_unit)"),
         why=("the curve maps the windows' unit to rates, so a line in another unit would not act on its values; a "
              "per-ROI noise unit and dF/F give the same a to within about 0.02 and a different b")),
    dict(id='record_table',
         point="'the record's dendrite table in the windows' unit'",
         proposed=("per glomerulus and odor the mean over every dendrite fly with the pair (read or not) of its "
                   "lab-window trial mean in that unit (window_tables.csv's lab), on E135's 28 glomeruli x megamat's "
                   "17 odors (all 476 entries present): the value E196's dendrite_table gives a pair no fly reads"),
         why=("the windows' tables keep the record's value where no fly reads a pair (E196's rule), so the record "
              "and both windows are one table in one unit. The alternative: a read pair's record value the mean of "
              "the reading flies' lab values, as the windows take theirs (DISAGREEMENTS, the levels)"),
         reading=("stands (ruling 2). Beside, of record, step 0's levels['sampling'] (`sampling_table`): on the 28 x 17"
                  " entries held by both kinds of fly (the seven dendrite flies' rows with both of the entry's in-pulse"
                  " samples, entry_early and entry_late), per kind (the flies that read the pair, the flies that do "
                  "not) the mean over the entries of each entry's mean over its flies of the lab window, the first and "
                  "the second in-pulse sample and the larger of the two (per fly); step 0's read-pair means on the 28 "
                  "(every loader glomerulus beside)")),
    dict(id='curve',
         point="'kept as a monotone curve: interpolated between its points and flat past its ends'",
         proposed=("the points are the record's 476 values and the base's own rates they are ranked onto (E135's "
                   "rank_assign: tied values share their rates' mean); linear interpolation between points "
                   "(np.interp), flat past the first and last; the inverse (arm L) linear between the same points, "
                   "tied rates taking their values' mean"),
         why="the entry's words; linear is the least that interpolates"),
    dict(id='own_rates',
         point="'ranked onto the base's own PN rates on E135's 28 glomeruli'",
         proposed=("the base's own PN rates in olfsysm's 'preset' reading (the reading of pn_rates) by E135's port on "
                   "the read's own build of the base, checked against olfsysm's layers (check_identity): arm T's on "
                   "E142's A1 stage (E196's imposed arm's route), arm L's on E196 step 2's build of the base; computed "
                   "in each read, the curve's sha256 recorded in each read's row and provenance, and the curves of a "
                   "base compared across its reads in the score"),
         why=("no saved run holds the own rates in the preset reading (E142's saved table holds them rank for rank and "
              "clipped), so step 0 has the curve's values and not its rates"),
         reading=("stands, with ruling 4's addition: within an arm and wiring the curves of its record, early and late "
                  "reads (their sha256 in the reads' rows) must be equal, else the arm is not scored (class "
                  "'not_scored', named); arm T's curve against arm L's at the fitted model on each wiring (the points "
                  "saved with their record reads, in each run's info 'arm_record' 'curve'; the largest difference over "
                  "both curves' points): the same within 1e-9 Hz, else named as one more difference between the arms, "
                  "turning nothing")),
    dict(id='outside',
         point="arm L: 'every glomerulus's early and late rates follow through the one curve'",
         proposed=("a glomerulus-odor rate outside the curve's range of rates (the 28's own rates: the inverse is not "
                   "defined there) keeps the base's own rate in both windows, counted and listed in the read's record "
                   "(E142's saved A1 tables show 1 such entry of the 26 other glomeruli's 442 on each wiring, DC4)"),
         why="'flat past its ends' gives no inverse past them; the alternative is to extend the end segments"),
    dict(id='clip',
         point="the tables' rates against what each PN can reach",
         proposed=("arm T: E135's rule unchanged (clip_table at its policy 'clip' and 0.1 Hz margin on the 28 "
                   "glomeruli's set entries), so that its record table is E135's rank-for-rank table; arm L and the "
                   "shapes: an entry within 1e-9 Hz of the base's own rate is set to it and not clipped (own rates are "
                   "reachable), every other entry clipped by the same rule; the counts in each read's record"),
         why=("E135's ruling 7; clipping the own rates of arm L's neutral line would move it away from the base's "
              "saved run for no reason"),
         reading=("stands (ruling 6); the clip and past-ends counts of each read go beside each arm's class "
                  "(classes.json, 'counts': per wiring and window n_clipped, past_ends_below, past_ends_above, "
                  "n_outside)")),
    dict(id='line_pairs',
         point="'the line through the bottom and top thirds of the fit half's pairs, sorted by the mean of their two "
               "windows'",
         proposed=("the fit half is E136's of the dendrite flies read under a1 (E196's lock: 2023-06-24/1, "
                   "2023-07-19/1, 2023-07-19/2); its pairs every read pair (pair_read) of those flies on every loader "
                   "glomerulus, each fly's mean over its read repeats in each window; the order sorted stably by the "
                   "two windows' mean, split in three by np.array_split (sizes within one, the larger first); the line "
                   "through the bottom third's and the top third's (mean early, mean late)"),
         why="the entry's words; the planner's probe is reproduced in dF/F (0.845 and 0.035; 0.83 and 0.043)",
         reading=("replaced (ruling 7): the fit half's read pairs on E135's 28 glomeruli, the ones the curve, arm T and"
                  " the model's input have (step 0's by_unit; 484 pairs), otherwise as proposed; every loader "
                  "glomerulus beside (step 0's all_glomeruli, the draft's 519 pairs with VA4), turning nothing")),
    dict(id='stop',
         point="'r under 0.95 over the read pairs, or the halves' lines differ in the sign of b'",
         proposed=("r is Pearson's over every read pair of the seven dendrite flies of the lab's value against the "
                   "mean of the two windows, in the windows' unit; the halves are E136's fit and held-out halves; b's "
                   "sign by np.sign (a b of 0 its own); with the stop, the read list is arm T's 6 reads (Part I's 2, "
                   "step 1's 4) and the shapes are not run either (they are the line's)"),
         why="the entry's words",
         reading=("stands, read on the 28 (ruling 8): r over the read pairs of the seven dendrite flies on E135's 28 "
                  "glomeruli, the halves' lines on the 28; every loader glomerulus beside")),
    dict(id='levels',
         point="arm L: 'the base's own PN rates are taken as the mean of the two windows'",
         proposed=("m = the curve's inverse of each own rate; early (2 m + b) / (1 + a) and late a x early - b, so "
                   "that their mean is m; on E135's 28 glomeruli the m are the record's values rank for rank, in the "
                   "model's own arrangement (not the record's: arm L carries the fall onto the base's own rates, arm T "
                   "the flies' tables); the rates the curve of each level; every glomerulus (all the stage's) and "
                   "every odor set by pn_rates; the record read the neutral line (a 1, b 0: m in both)"),
         why="the only levels with mean m on the line"),
    dict(id='shapes',
         point="'the same mean fall as a pure scaling and as a pure subtraction, and the line at 1.5 times its fall'",
         proposed=("the line's mean fall at the fit half's pairs, (1 - a) e + b with e their mean early value; the "
                   "scaling late = s x early with (1 - s) e that fall; the subtraction late = early - c with c that "
                   "fall; the dose a' = 1 - 1.5 (1 - a), b' = 1.5 b; each placed about m as the line is; all read on "
                   "arm L's route at the fitted model, against arm L's record read there"),
         why="the entry names the mean fall, not the pairs it is taken over; the line's own pairs are its",
         reading=("stands, on ruling 7's pairs (ruling 10): the mean fall and the mean early value of the fit half's "
                  "read pairs on E135's 28 glomeruli")),
    dict(id='routes',
         point="'given to the fitted model's PN stage ... as E142's arm was' (arm T); arm L's route; 'no new hold'",
         proposed=("arm T on E196's imposed arm's route: E142's main arm on A1's own PN stage at the parameters of "
                   "E142's saved run on the wiring (APL on and off), A1's normalization; arm L and the shapes on E196 "
                   "step 2's read path at the base's saved megamat parameters (E195's start_of), pn_rates added to the "
                   "base's kwargs; so arms T and L at the fitted model run at different saved parameters, each read "
                   "against its own record read"),
         why=("the entry reads arm L's neutral line against 'each base's saved run', which for the family is E171's; "
              "arm T is E142's arm, at its saved run's parameters as E196 read it"),
         reading=("stands (ruling 11); every table that sets the arms side by side names each arm's route (score.csv, "
                  "window_errors.csv and placement.csv 'route', classes.json 'routes')")),
    dict(id='part_I',
         point=("'its read lies within a tolerance fixed in the lock of the saved run of E196's imposed arm'; "
                "'where route 1 does not return it, the arm's record read is its reference'"),
         proposed=("arm T's record read against E196's A1_imposed_record_megamat_<wiring> (E142's saved run, which "
                   "E196 returned exactly): on each wiring the boutons' and the claws' response rate of the window of "
                   "record (E179's reader, its curve set on each run's own window) within the stage's spread (0.015, "
                   "0.017); the KC somata's response rates beside. Exact agreement is not expected: arm T's record is "
                   "the lab window in single-sample noise units, E142's table E135's trial-noise units, and their "
                   "arrangements differ (Spearman 0.978 over the 476 entries). Arm L: 'returns it' where no entry of "
                   "the spike counts or responses differs in either condition"),
         why="the entry fixes the tolerance in the lock and names no measure; these are the measures the classes read",
         reading=("replaced in one part (ruling 12): arm T's record read is read through the curve, noise and criterion"
                  " set on E196's saved imposed read, as a window of it (`windows_reading` of E196's "
                  "combined_run(saved, ours, ours)), with the regions the same, and its boutons' and claws' response "
                  "rate is within 0.015 and 0.017 (as response rates) of the saved read's own (combined_run(saved, "
                  "saved, saved)); its value through its own curve (the draft's reading) and the somata's response "
                  "rates beside. Arm L's part stands")),
    dict(id='measures',
         point="'by E196's step 2's reader, with the stage's curve, noise and criterion set once on the arm's record "
               "read'",
         proposed=("E196's combined_run of the arm's record, early and late reads, read by E179's model_windows and "
                   "model_index on each wiring (its seed index in E179's wirings), the curve set on the record read's "
                   "window; the arm's record value 1 (one input in both windows)"),
         why="E196's reader, unchanged",
         reading=("stands, with ruling 13's precision: a wiring whose record, early and late reads do not keep the same"
                  " regions at a stage is not read there (no kept and no index at that stage, no class on the wiring: "
                  "the arm's class is 'not_read') and is named")),
    dict(id='beside',
         point="'the KC somata's responders, and megamat's boutons and claws in the early and the late window against "
               "that window's flies (E173's reader), as the change from the arm's record read'",
         proposed=("the somata: the model's KC response rate with APL on of the late read over the early read's; the "
                   "windows: E173's flies_for of the window and half and E136's StageLoss (strength by odor) on the "
                   "boutons and claws of each read and of the arm's record read, per wiring, on all flies and each "
                   "half, and the change read minus record"),
         why="E173's reader, unchanged",
         reading=("stands, with ruling 14's addition: a placement table at no extra read (placement.csv, classes.json "
                  "'placement'): per arm, wiring and measure each window's value over the arm's record read's, as the "
                  "mean PN rate on E135's 28 glomeruli (each read's table of PN rates), the response rates at the "
                  "boutons and the claws (the record read's through its own curve, the windows' through the record "
                  "read's) and the somata's response rate with APL on; arm T's rows state ruling 2's cause (D3)")),
    dict(id='classes',
         point="the classes' edges, and 'the boutons' fall alone'",
         proposed=("'makes': responders kept inside E173's 90 % interval (unrounded: 0.625 to 0.732, 0.456 to 0.578) "
                   "at both stages on both wirings with the index over 1 (strictly); 'a part': (1 - kept) / (1 - the "
                   "flies' value) at least 1/3 at both stages on both wirings; 'the boutons' fall alone': the boutons "
                   "'makes' on both wirings and the claws on neither; 'does not carry': the boutons keep 0.90 or more "
                   "on both wirings; the first that holds; a near-tie where the wirings differ on any"),
         why="the entry's classes; it does not define 'the boutons' fall alone'",
         reading=("replaced in one part (ruling 15): 'the boutons' fall alone' is the boutons a third of the way or "
                  "more on both wirings (0.893 or less kept) where 'a part' fails at the claws (over 0.835 on a "
                  "wiring); the near-tie test reads the boutons' third of the way and 'does not carry'; boutons between"
                  " 0.893 and 0.90 on both wirings have no class ('none'); the rest as proposed")),
    dict(id='letter',
         point=("'the first of (z), (a), (b), (c) that applies'; 'a near-tie: the wirings, or arms T and L, disagree; "
                "it is named and turns no letter'; arm T 'as a lead' under the stop rule"),
         proposed=("(z) where Part I fails (arm T's identity on either wiring); else the letter on which arms T and L "
                   "agree at the fitted model ((a) makes, (b) a part or the boutons alone, (c) does not carry); where "
                   "they disagree, no letter and the near-tie named; the family's arm L named beside where its class "
                   "differs; under the stop rule arm T's class is given as a lead with no letter"),
         why="the entry names no rule between the bases; arms T and L are both read at the fitted model",
         reading=("replaced (ruling 16): at the fitted model, each arm on both wirings, (z) where Part I fails; (a) "
                  "where both arms make the fall; (b) where both carry a part or more ('makes', 'part' or 'the boutons'"
                  " fall alone') and are not both 'makes'; (c) where both do not carry; else no letter, a near-tie "
                  "named with each arm's class. E205's gate (classes.json 'e205_gate'): met by (a), (b) or a near-tie, "
                  "not met by (z) or (c), pending until every listed read is done; a near-tie in which arm L does not "
                  "carry on both wirings is flagged ('arm_L_not_carry'), to be said in the Status and in chat. The "
                  "family's arm L is named beside where its class differs, turning nothing; under the stop rule arm T's"
                  " class is a lead, as proposed")),
    dict(id='shape_matters',
         point="(d) 'the line or the subtraction gives an index over 1 where the scaling does not'",
         proposed=("the index over 1 at both stages on both wirings for arm L at the fitted model (step 1) or the "
                   "subtraction (step 2), and not for the scaling"),
         why="the classes' 'index over 1' read at both stages and wirings"),
    dict(id='nearer_late',
         point="(e) 'the late read's error under the arm's record read's in the late window by more than the stage's "
               "spread, on both wirings against both halves'",
         proposed=("at the boutons and the claws both; (e) beside where any of step 1's arms (T at the fitted model, L "
                   "at both bases) is nearer late, the arms named; the shapes' named beside, giving no (e)"),
         why="the entry's (e) is megamat's boutons and claws together"),
    dict(id='lanes',
         point="the read order",
         proposed=("hal-1 and hal-2 by claims (E196's part_read); Part I's six first, then steps 1 and 2 once Part I's "
                   "verdict passes (identity.json, written by the lane that finds Part I done); a lane polls while "
                   "Part I runs elsewhere"),
         why="'If arm T's identity fails, it stops'"),
)

DISAGREEMENTS: Tuple[dict, ...] = (
    dict(id='D1', text=(
        "E196's imposed arm checks E142's saved table within 1e-9 Hz (50a3e7b: E142's M1 run was made on viki, its A1 "
        "PN rates 1.4e-14 Hz off hal's). Arm T's record identity compares two tables made in one process from one "
        "stage (the curve and E135's rank rule), so it is exact (0 entries differ); its read is compared with E196's "
        "saved imposed read by the tolerance of 'part_I', not entry for entry.")),
    dict(id='D2', text=(
        "The entry quotes the flies' intervals rounded (0.62 to 0.73 at the boutons); the code reads E173's unrounded "
        "values (0.6250 to 0.7320), as E196's step 2 did.")),
    dict(id='D3', text=(
        "The windows sit above the record (step0.json's levels, noise units): on the 417 of 476 entries a window "
        "replaces, the record's table averages 3.69, the early window 5.41 and the late 3.89. Two causes: the record "
        "averages every fly with the pair, read or not, a window only the flies that read it; and on the read pairs "
        "the lab window lies below the two windows' mean (4.13 against 4.43, r 0.98). Arm L takes the record as the "
        "windows' mean, as the entry says; arm T reads the levels as they are, so its early read lies above its record "
        "read. Information for the planner ('record_table' names the alternative), not a choice."),
         numbers=("the draft's (ba8b2bc): the read-pair means on every loader glomerulus; step 0's levels hold them "
                  "on E135's 28 since the rulings ('read_pairs'; 'read_pairs_all_glomeruli' beside)")),
)


def lock_draft(s0: Optional[Mapping] = None) -> dict:
    """The lock's draft: the definitions, step 0's numbers (`step0`), the read list and budget, the classes, outcomes
    and chances (under the rulings; the entry's first ones beside), E205's gate, the constants, the sources' sha256,
    the open points with the code's proposed readings (and 'reading', the reading as coded where a ruling replaced or
    added to it) and the disagreements (D1 to D3). Status 'draft': no model read runs under it."""
    s0 = step0() if s0 is None else dict(s0)
    lk196 = _read_json(E196_LOCK)
    rec = dict(
        experiment=EXPERIMENT, status='draft', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, spec_note=SPEC_NOTE,
        definitions=dict(
            windows=("E196's under amendment a1, from the shared directory's data/megamat_orn_pn_windows/"
                     "window_tables.csv: the seven dendrite flies' read pairs, with E136's halves. No trace is read "
                     "anew."),
            one_curve=("The record's dendrite table in the windows' unit, ranked onto the base's own PN rates on "
                       "E135's 28 glomeruli (E135's rule), kept as a monotone curve: interpolated between its points "
                       "and flat past its ends. The same curve reads every window and arm of a base."),
            arm_T=("Each window's dendrite table (E196's; a pair no fly reads keeps the record's value) through the "
                   "one curve, given to the fitted model's PN stage on the 28 glomeruli by olfsysm's pn_rates, as "
                   "E142's arm was. The other glomeruli keep the fitted model's own rates."),
            arm_L=("The fall as two numbers, late = a x early - b: the line through the bottom and top thirds of the "
                   "fit half's pairs, sorted by the mean of their two windows. The base's own PN rates are taken as "
                   "the mean of the two windows, and every glomerulus's early and late rates follow through the one "
                   "curve. Bases: the fitted model and the unrefitted family."),
            shapes=("At the fitted model: the same mean fall as a pure scaling and as a pure subtraction, and the line "
                    "at 1.5 times its fall."),
            reads=("Megamat at the half-second pulse, at the saved megamat factors with no new hold, on the "
                   "hemibrain's wiring and M1 (E196's step 2's rule). Each arm has its own record read through the "
                   "same route."),
            measures=("By E196's step 2's reader, with the stage's curve, noise and criterion set once on the arm's "
                      "record read: responders kept late over early and the form index at the boutons and the claws, "
                      "on the same regions in both windows."),
            beside=("The KC somata's responders, and megamat's boutons and claws in the early and the late window "
                    "against that window's flies (E173's reader), as the change from the arm's record read."),
            classes=("E196's. 'Makes the fall': inside the flies' intervals at both stages on both wirings (0.62 to "
                     "0.73 at the boutons, 0.456 to 0.578 at the claws), with the index over 1. 'A part': a third of "
                     "the way or more from the arm's record to the flies' at both stages on both wirings. 'Does not "
                     "carry': the boutons keep 0.90 or more on both wirings."),
            nearer_late=("The late read's error under the arm's record read's in the late window by more than the "
                         "stage's spread (0.015 at the boutons, 0.017 at the claws), on both wirings against both "
                         "halves."),
            near_tie="The wirings, or arms T and L, disagree. It is named and turns no letter.",
            budget='32 reads'),
        step0=s0, reads=s0['reads'], budget=READ_CAP, arms=list(ARMS), arm_words=ARM_WORDS, base_words=BASE_WORDS,
        wirings=list(WIRINGS), units=UNIT, stop_r=STOP_R, dose=DOSE, kept_not_carry=KEPT_NOT_CARRY,
        part_share=PART_SHARE, spreads=SPREADS, downstream=DOWNSTREAM, own_tol_hz=OWN_TOL_HZ,
        classes=CLASS_WORDS, letter_of_class=LETTER_OF_CLASS, carries=list(CARRIES), outcomes=OUTCOMES,
        chances=CHANCES, outcomes_entry=OUTCOMES_ENTRY, chances_entry=CHANCES_ENTRY,
        outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE), follows=FOLLOWS, e205_gate=E205_GATE_WORDS,
        arm_L_flag=ARM_L_FLAG_WORDS, routes=ROUTE_WORDS, d3=D3_WORDS,
        sources=dict(e196_lock_sha256=lk196.get('sha256'), windows_sha256=s0['windows_file']['sha256'],
                     e135_glomeruli=s0['glomeruli'], e196_imposed_record=E196_IMPOSED_RECORD),
        open_points=[dict(p, status='proposed') for p in OPEN_POINTS],
        disagreements=[dict(x, status='proposed') for x in DISAGREEMENTS],
        realism=("Megamat only, at 10^-3 on both sides: no number involves paa, euc or -aPine, and no APL16 read is "
                 "made, so no band can be left. Hard to defend, named in advance: single samples about 1.7 s apart "
                 "read as windows; dF/F read as rates through one curve; the line carried to glomeruli that were not "
                 "recorded; each window run as its own half-second pulse."),
        holds=['no fit, no search, no input factor, no olfsysm change (pn_rates is the committed option)',
               'megamat at 10^-3 only; no APL16 read', 'no trace and nothing from Tom/2p_data is read anew'],
        commits=_commits(), host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def _is_ancestor(commit: str) -> bool:
    """Whether `commit` names a commit of this repository that HEAD contains (git merge-base --is-ancestor)."""
    import subprocess
    r = subprocess.run(['git', 'merge-base', '--is-ancestor', str(commit), 'HEAD'], cwd=H.HERE, capture_output=True,
                       text=True)
    return r.returncode == 0


def read_rulings(path: Optional[Path] = None) -> dict:
    """The planner's rulings on the open points and the disagreements (experiments/E204_rulings.json: 'planner',
    'when', 'applied_by' and 'rulings', a list of {'id', 'ruling', 'stands'} with 'code' naming the commit that
    implements a ruling that does not let the proposed reading stand, or adds to it). RuntimeError where a point or a
    disagreement has no ruling, a changed reading no code, or a code a commit HEAD does not contain."""
    path = RULINGS_COPY if path is None else Path(path)
    r = _read_json(path)
    if not r:
        raise RuntimeError(f'{path.name} is missing: the open points await a ruling')
    ruled = {x['id']: x for x in r.get('rulings', [])}
    missing = [p['id'] for p in (*OPEN_POINTS, *DISAGREEMENTS) if p['id'] not in ruled]
    if missing:
        raise RuntimeError(f'open points without a ruling: {missing}')
    changed = [i for i, x in ruled.items() if not x.get('stands') and not x.get('code')]
    if changed:
        raise RuntimeError(f'rulings that change a reading without the code that implements it: {changed}')
    unknown = sorted({str(x['code']) for x in ruled.values() if x.get('code') and not _is_ancestor(str(x['code']))})
    if unknown:
        raise RuntimeError(f'rulings whose code is not a commit HEAD contains: {unknown}')
    for k in ('planner', 'when', 'applied_by'):
        if not str(r.get(k, '')).strip():
            raise RuntimeError(f'{path.name} has no {k!r}')
    return r


def _ruled(p: Mapping, by: Mapping[str, Mapping]) -> dict:
    x = by[p['id']]
    return dict(p, status='ruled', ruling=x['ruling'], stands=bool(x.get('stands')),
                **({'code': x['code']} if x.get('code') else {}))


def lock_final() -> dict:
    """The final lock: the draft made again (its step 0 and read list must equal the committed draft's, else
    RuntimeError), its open points and disagreements given their rulings (`read_rulings`), status 'locked' and its
    sha256."""
    old = _read_json(LOCK_COPY)
    if old.get('status') != 'draft':
        raise RuntimeError(f'{LOCK_COPY.name} is not a draft ({old.get("status")!r})')
    rul = read_rulings()
    rec = lock_draft()
    for k in ('step0', 'reads'):
        a = {kk: v for kk, v in rec[k].items() if kk not in ('e142_preview',)} if k == 'step0' else rec[k]
        b = {kk: v for kk, v in old[k].items() if kk not in ('e142_preview',)} if k == 'step0' else old[k]
        if json.dumps(a, sort_keys=True) != json.dumps(b, sort_keys=True):
            raise RuntimeError(f"the draft's {k} changed since it was committed")
    by = {x['id']: x for x in rul['rulings']}
    rec.pop('sha256', None)
    rec['open_points'] = [_ruled(p, by) for p in rec['open_points']]
    rec['disagreements'] = [_ruled(p, by) for p in rec['disagreements']]
    rec.update(status='locked', rulings=dict(planner=rul['planner'], when=rul['when'], applied_by=rul['applied_by'],
                                             **({'source': rul['source']} if rul.get('source') else {})),
               draft_sha256=old.get('sha256'))
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def part_lock(log=print, final: bool = False) -> dict:
    """Writes the draft to experiments/E204_lock.json and results/.../lock_draft.json (the same bytes), or with `final`
    the final lock (`lock_final`) to experiments/E204_lock.json and results/.../lock.json. A final lock is not
    rewritten."""
    old = _read_json(LOCK_COPY)
    if old.get('status') == 'locked':
        raise PermissionError(f'{LOCK_COPY.name} is final: it is not rewritten')
    rec = lock_final() if final else lock_draft()
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    (results_dir() / (LOCK_NAME if final else DRAFT_NAME)).write_text(txt)
    if final:
        log(f'wrote the final lock {LOCK_COPY} (sha256 {rec["sha256"][:12]}); commit it before any read')
    else:
        s = rec['step0']
        log(f"wrote the draft {LOCK_COPY} ({len(rec['open_points'])} open points, proposed); stop rule "
            f"{s['stop']['stop']}: {s['stop']['why']}; {len(rec['reads'])} reads")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('step0', 'lock', 'plan', 'list', 'read', 'identity', 'score'))
    ap.add_argument('--final', action='store_true', help='with --part lock: the final lock from the rulings')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    a = ap.parse_args(argv)
    log = lambda m: print(m, flush=True)
    if a.part == 'lock':
        part_lock(log=log, final=a.final)
        return
    if a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, log=log)
        return
    dict(step0=part_step0, plan=part_plan, list=part_list, identity=part_identity, score=part_score)[a.part](log=log)


if __name__ == '__main__':
    main()

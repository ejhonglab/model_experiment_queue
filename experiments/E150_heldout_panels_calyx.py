#!/usr/bin/env python3
"""E150, what each panel's flies can decide about the calyx and about the additive term of the antennal lobe's
normalization (experiment_priorities.md, E150; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-11-28 11:55; disco's parts claimed 2026-11-28 12:15: the lock, the points' interface, part A, the score and the
write-up; atlas's: the input flies of validation2 and the mixtures in E147's module, the lock's part-B section and part
B's score in experiments/E150_input_flies.py; hal's: the runner, experiments/E150_reads.py).

Part A (no simulation) reads every saved setting at the somata of validation2, the control mixtures and the APL16 panel
(the kiwi mixtures beside) on every view, against both halves of every split of each panel's flies by each half's own
reading, the panels against each other, and the ladders of the additive term and of the dose. Part B reads the family and
A1 on validation2's and the mixtures' inputs with each of their own ORN flies (model flies). Nothing is fitted.

The interface for atlas's and hal's parts (every name below is in this module):
- Part B's settings (PART_B_SETTINGS): 'family' (the unrefitted family at each wiring's held point, E136's FAMILY),
  'A1' (E136's A1 at its classed point, measure_strength/fit_A1.json classed_z), and step 7's 'F1000' and 'K1000'
  (E139's F_inhadd1000 and K_inhadd1000: A1's model at E139's `point_z`), each with `setting_arm(setting)` (E136's arm
  and coordinates) and `setting_wirings(step, setting)`.
- Part B's inputs (PART_B_INPUTS): 'validation2' and 'mixtures' (E134's `panel_input('mixtures')`: one input with both
  mixture panels' 16 stimuli, as E136's reads read it); `input_panel_names(inp)` is (inp,). An input fly is atlas's, in
  experiments/E150_input_flies.py (`I`): `I.input_fly(fly, inp)` (variant 'repro' by default), `I.input_flies(inp)`
  (f0..f5 for validation2, f0..f8 for the mixtures, by date and fly number: this module's `input_fly_labels(inp)`),
  `I.zero_deviation_input(inp)` (the lab's input bitwise, for IDENTITY_FLY 'zero'), `I.lab_input(inp)`,
  `I.fly_key(fly, inp)`; 'megamat' and 'apl16' pass through to E147's module. The lock's part_b.input_panels, written
  at 12:21 before atlas's names were posted, lists 'control' and 'kiwi' for the mixtures; atlas's section, appended by
  `part_lock_input_flies`, records the inputs as atlas's module reads them, and supersedes it.
- `Point(step, setting, input, fly, wiring)` (a namedtuple, E147's form); `point_tag(setting, input, fly, wiring)` =
  '<setting>_<input>_<fly>_<wiring>', e.g. 'family_validation2_f3_P3'; `parse_tag(tag)` -> (setting, input, fly, wiring).
- `planned_points(step)` in a forward lane's order: step 5 (the identity runs, 2): the family with IDENTITY_FLY on
  IDENTITY_WIRING, validation2 then the mixtures; step 6 (180): validation2 first (the family on all eight wirings, 48,
  then A1 on T, 24), then the mixtures (the family 72, A1 36), fly by fly within a wiring, T wirings first; step 7 (48,
  only if validation2's strength reads the calyx, `step7_open()`): F1000 then K1000 with validation2's six input flies
  on T. `planned_points(7)` raises before the score's part-A class allows it.
- `read_extra(pt)`: the fields of a read's row beside E136's own (step, setting, input, fly, input_variant).
- Folders: `results_dir()` (<shared>/results/E150_heldout_panels_calyx/: the rows reads_<host>_<lane>.csv, claims/,
  identity/), `local_dir(part='')` (outputs/E150_heldout_panels_calyx/), `archive_dir()`
  (<shared>/data/model_outputs/E150_heldout_panels_calyx/), `run_dirs(step, setting, input, wiring, fly)`
  (outputs/.../step<k>/<setting>/<input>/<wiring>/<fly>/ and its archive twin, E134's step-3 layout).
- READ_COLUMNS (the columns part B's score reads, E147's plus 'input'), `reads_table()`, `is_held(row)` (E136's
  HOLD_TOL on both counts, no factor at a bound), `require_lock(part='A'|'B')`: part 'B' also requires the lock's
  'input_flies' section (atlas's) and refuses before it.
- The lock's part-B section (the revision hook): atlas's `E150_input_flies.lock_section() -> dict` (the input flies of
  both inputs, E85's slope and reliabilities recomputed for each set of flies, each input fly's sha256), appended by
  this module's `--part lock_input_flies` (`part_lock_input_flies`) as the lock's 'input_flies' with a revision entry,
  before any part-B read (PermissionError once a part-B row, claim or run exists); then commit both copies. Part A reads
  the lock without that section, so its statistics need not wait.
- Part B's score: atlas's `I.score_part_b(lock) -> dict` (with its tables), called by this module's `--part score`
  beside part A's classes.

Design (the entry's): step 0 (`--part step0`, no simulation: the identities and the prediction per reading); part A
(`--part views` reads every setting's somata on the held-out inputs with each half's own reading, `--part part_a` its
steps 1 to 4); part B (hal's runner, atlas's input flies and score); the score (`--part score`); variants (later).

Outputs: <shared>/results/E150_heldout_panels_calyx/ (lock.json, step0.json, prediction.json, views/, part_a_*.csv,
reads_<host>_<lane>.csv, claims/, identity/, score_*.csv, classes.json, provenance_<part>.json);
outputs/E150_heldout_panels_calyx/ (the runs, chunks); data/model_outputs/E150_heldout_panels_calyx/ (the runs' twin).

Holds (CLAUDE.md, the entry): no olfsysm change; nothing fitted, searched or weighted; no setting chosen by a held-out
panel; no measure, class or yardstick changed; validation2 read as a held-out panel, nothing chosen from E138's readings
of it; Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat
flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E150_heldout_panels_calyx --part lock     # then commit experiments/E150_lock.json
    ./venv/bin/python -u -m experiments.E150_heldout_panels_calyx --part step0
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E150_heldout_panels_calyx --part views
    ./venv/bin/python -u -m experiments.E150_heldout_panels_calyx --part part_a
"""
from __future__ import annotations

import argparse
import json
import os
import re
import socket
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E150_heldout_panels_calyx'
SCRIPT = 'experiments/E150_heldout_panels_calyx.py'
RUNNER = 'experiments/E150_reads.py'
PART_B_MODULE = 'experiments/E150_input_flies.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E150_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 11:55'
E134, E136, E139, E141 = 'E134_population_baseline', 'E136_stage_population_fit', 'E139_normalization_ladder', \
    'E141_kckc_rise_forms'
E143, E145, E147, E148, E149 = 'E143_megamat_fly_sampling', 'E145_stage_fit_replication', 'E147_megamat_input_flies', \
    'E148_megamat_other_views', 'E149_two_view_picks'
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

# ---------------------------------------------------------------------------
# part A: the readings, the panels' flies, the settings and the sets

# a held-out panel's somata as E143 keys them ('stage/panel/condition'), the input each is read on, its role
PANELS: Dict[str, Tuple[str, str]] = {
    'kc_soma/validation2/on': ('validation2', 'held out'),
    'kc_soma/cmix/on': ('mixtures', 'held out'),
    'kc_soma/apl16/on': ('apl16', 'held out'),
    'kc_soma/apl16/off': ('apl16', 'held out'),
    'kc_soma/kmix/on': ('mixtures', 'beside'),
}
HELD_OUT: Tuple[str, ...] = tuple(k for k, (_, r) in PANELS.items() if r == 'held out')
VIEWS: Tuple[str, ...] = ('strength', 'sharing', 'breadth', 'all')
# the splits of each panel's flies: every split as E143's `stage_splits` where there are at most SPLITS_ALL_MAX of them,
# otherwise N_SEEDED seeded halves (hal's `split_halves(n, N_SEEDED, SPLIT_SEED)`, E143's seed)
SPLITS_ALL_MAX = 35
N_SEEDED, SPLIT_SEED = 200, 0
# "decided" (E148's lock): DECIDED_MEDIAN at the median split and DECIDED_MIN at the least (the 5th percentile with more
# than SPLITS_ALL_MAX splits)
DECIDED_MEDIAN, DECIDED_MIN, LEAST_PERCENTILE = 0.8, 0.5, 5.0
# "agree" / "oppose" (the entry's): over N_BOOT joint resamples of both panels' flies (BOOT_SEED)
AGREE_MEDIAN, AGREE_SHARE = 0.5, 0.95
N_BOOT, BOOT_SEED = 1000, 0
# "places" / "pushes" / "silent" along a ladder
PLACES_SHARE = 0.8
CHECK_TOL = 0.02                    # E143's read-once check

# the saved settings (the entry's 27): E143's 19 read on all three held-out inputs, E145's three classed points and
# E149's five picks; their sets
E143_SETTINGS_ALL_INPUTS = ('family', 'E136:A0', 'E136:A1', 'E136:A2', 'E136:A3', 'E136:A4', 'E139:F_inhadd100',
                            'E139:F_inhadd314', 'E139:F_inhadd1000', 'E139:F_inhadd3141', 'E139:B_inhadd314',
                            'E139:B_inhadd1000', 'E139:K_inhadd1000', 'E139:A0_inhadd314', 'E141:D1.8_inhadd1000',
                            'E141:D5.8_inhadd1000', 'E141:N_inhadd1000', 'E141:G_inhadd1000', 'E141:S_inhadd1000')
E145_POINTS = ('E145_X', 'E145_F', 'E145_W')
E149_PICKS = ('E149_A1e46', 'E149_Xe21', 'E149_Fe86', 'E149_We24', 'E149_Fe116')
SETTINGS: Tuple[str, ...] = E143_SETTINGS_ALL_INPUTS + E145_POINTS + E149_PICKS
SETS: Dict[str, Tuple[str, ...]] = {
    'all': SETTINGS,
    'inhadd1000': ('E136:A1', 'E139:F_inhadd1000', 'E139:B_inhadd1000', 'E139:K_inhadd1000', 'E141:D1.8_inhadd1000',
                   'E141:D5.8_inhadd1000', 'E141:N_inhadd1000', 'E141:G_inhadd1000', 'E141:S_inhadd1000'),
    'family_norm': ('family', 'E136:A0', 'E136:A2', 'E136:A3', 'E136:A4'),
    'fit_points': ('E136:A1',) + E145_POINTS + E149_PICKS,
}
# the ladders: (setting, its level) in order
LADDERS: Dict[str, Tuple[Tuple[str, float], ...]] = {
    'additive_term': (('family', 31.4088), ('E139:F_inhadd100', 100.0), ('E139:F_inhadd314', 314.0),
                      ('E139:F_inhadd1000', 1000.0), ('E139:F_inhadd3141', 3141.0)),
    'dose': (('E139:B_inhadd1000', 1.0), ('E141:D1.8_inhadd1000', 1.8), ('E136:A1', 3.24),
             ('E141:D5.8_inhadd1000', 5.83)),
}

# ---------------------------------------------------------------------------
# part B: settings, inputs, points

PART_B_SETTINGS: Tuple[str, ...] = ('family', 'A1', 'F1000', 'K1000')
PART_B_INPUTS: Tuple[str, ...] = ('validation2', 'mixtures')
STEP7_SETTINGS: Tuple[str, ...] = ('F1000', 'K1000')
E139_VARIANT_OF = {'F1000': 'F_inhadd1000', 'K1000': 'K_inhadd1000'}
IDENTITY_FLY = 'zero'
IDENTITY_WIRING = 'P3'
INPUT_VARIANT = 'repro'                 # E147's DEVIATION: the input flies' reproducible deviations
HOLD_TOL = 0.005
PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                               'wKCKC_scale')
READ_COLUMNS: Tuple[str, ...] = (
    'tag', 'step', 'setting', 'input', 'fly', 'wiring', *PARAM_KEYS, *(f'off_{k}' for k in PARAM_KEYS), 'thr_factor',
    'apl_factor', 'n_on', 'n_off', 'target_on', 'target_off', 'frac_on_target', 'frac_off_target', 'at_bound_thr',
    'at_bound_apl', 'held', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'input_sha256', 'input_variant',
    'pn_inhadd', 'pn_inhsc', 'hold_n_sims', 'seconds', 'host', 'lane', 'time', 'threads', 'queue_commit', 'queue_dirty',
    'pyolfsysm_commit', 'pyolfsysm_dirty')
Point = namedtuple('Point', 'step setting input fly wiring')


# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}


def results_dir() -> Path:
    """<shared>/results/E150_heldout_panels_calyx/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E150_heldout_panels_calyx/[<part>/] in this checkout (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E150_heldout_panels_calyx/ (not created)."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


# ---------------------------------------------------------------------------
# part B's settings, input flies, points and tags

def setting_arm(setting: str) -> Tuple[str, Optional[Dict[str, float]]]:
    """(E136's arm whose model a part-B setting is, its coordinates; None for the family's held point): 'family' ->
    (E136's FAMILY, None); 'A1' -> ('A1', E136's `fitted_z('A1')` on its adopted measure); 'F1000' / 'K1000' -> ('A1',
    E139's `point_z` of F / K at pn_inhadd 1000)."""
    from experiments import E145_stage_fit_replication as E
    if setting not in PART_B_SETTINGS:
        raise ValueError(f'{setting=} not in {PART_B_SETTINGS}')
    if setting == 'family':
        with E.e136() as F:
            return F.FAMILY, None
    if setting == 'A1':
        with E.e136() as F:
            return 'A1', dict(F.fitted_z('A1'))
    from experiments import E139_normalization_ladder as E139m
    s, r = E139m.parse_variant(E139_VARIANT_OF[setting])
    return 'A1', dict(E139m.point_z(s, r))


def setting_wirings(step: int, setting: str) -> Tuple[str, ...]:
    """The wirings a setting is read on in a step: the family on all eight (step 6), A1 on T (step 6), step 7's on T."""
    if int(step) == 6 and setting == 'family':
        return T_WIRINGS + S_WIRINGS
    return T_WIRINGS


def input_panel_names(inp: str) -> Tuple[str, ...]:
    """atlas's input names in experiments/E150_input_flies.py for a part-B input: (inp,) ('mixtures' is one input with
    both mixture panels' stimuli). The committed lock's part_b.input_panels (written before atlas posted the names)
    lists 'control' and 'kiwi' for the mixtures; atlas's appended section supersedes it."""
    if inp not in PART_B_INPUTS:
        raise ValueError(f'{inp=}')
    return (inp,)


N_INPUT_FLIES: Dict[str, int] = {'validation2': 6, 'mixtures': 9}


def input_fly_labels(inp: str) -> Tuple[str, ...]:
    """The input flies' labels of a part-B input ('f0', ...), atlas's order (E147's `input_flies(panel)`)."""
    return tuple(f'f{i}' for i in range(N_INPUT_FLIES[inp]))


def point_tag(setting: str, inp: str, fly: str, wiring: str) -> str:
    """'<setting>_<input>_<fly>_<wiring>', e.g. 'family_validation2_f3_P3' (ValueError for an unknown part)."""
    if setting not in PART_B_SETTINGS or inp not in PART_B_INPUTS or wiring not in WIRINGS \
            or fly not in input_fly_labels(inp) + (IDENTITY_FLY,):
        raise ValueError(f'{setting=} {inp=} {fly=} {wiring=}')
    return f'{setting}_{inp}_{fly}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(setting, input, fly, wiring) of a tag (`point_tag`'s inverse)."""
    m = re.fullmatch(r'(' + '|'.join(PART_B_SETTINGS) + r')_(' + '|'.join(PART_B_INPUTS) + r')_(f\d+|' + IDENTITY_FLY +
                     r')_([A-Za-z0-9]+)', str(tag))
    if not m:
        raise ValueError(f'{tag!r} is not a tag of {EXPERIMENT}')
    setting, inp, fly, wiring = m.groups()
    point_tag(setting, inp, fly, wiring)
    return setting, inp, fly, wiring


def planned_points(step: int) -> List[Point]:
    """A step's points in a forward lane's order (the module docstring): step 5 the identity runs (2), step 6 the 180
    reads (validation2 first), step 7 the 48 that wait on validation2's strength reading the calyx (`step7_open`)."""
    step = int(step)
    if step == 5:
        return [Point(5, 'family', inp, IDENTITY_FLY, IDENTITY_WIRING) for inp in PART_B_INPUTS]
    if step == 6:
        pts = []
        for inp in PART_B_INPUTS:
            for setting in ('family', 'A1'):
                for w in setting_wirings(6, setting):
                    pts += [Point(6, setting, inp, f, w) for f in input_fly_labels(inp)]
        return pts
    if step == 7:
        if not step7_open():
            raise RuntimeError("step 7 waits for the score's part-A class: validation2's strength reads the calyx")
        return [Point(7, s, 'validation2', f, w) for s in STEP7_SETTINGS for w in T_WIRINGS
                for f in input_fly_labels('validation2')]
    raise ValueError(f'{step=}: 5, 6 or 7')


def step7_open() -> bool:
    """Whether step 7 may run: part A's class "reads the calyx" holds for validation2's somata on strength
    (results/.../part_a_classes.json)."""
    p = results_dir() / 'part_a_classes.json'
    if not p.exists():
        return False
    cl = json.loads(p.read_text())
    return bool(((cl.get('reads_calyx') or {}).get('kc_soma/validation2/on') or {}).get('strength'))


def read_extra(pt: Point) -> dict:
    """The fields of a read's row beside E136's own: step, setting, input, fly, input_variant."""
    return dict(step=int(pt.step), setting=pt.setting, input=pt.input, fly=pt.fly,
                input_variant='zero' if pt.fly == IDENTITY_FLY else INPUT_VARIANT)


def run_dirs(step: int, setting: str, inp: str, wiring: str, fly: str) -> List[Path]:
    """Where a read's runs are written and found: outputs/E150_heldout_panels_calyx/step<k>/<setting>/<input>/<wiring>/
    <fly>/ (created) and its archive twin (not created)."""
    rel = Path(f'step{int(step)}') / setting / inp / wiring / fly
    return [local_dir(str(rel)), archive_dir() / rel]


def reads_table() -> pd.DataFrame:
    """Every lane's rows (results/.../reads_*.csv), the last per tag."""
    fs = [pd.read_csv(f) for f in sorted(results_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=list(READ_COLUMNS))
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def _truthy(x) -> bool:
    return str(x).strip().lower() in ('true', '1', '1.0')


def is_held(row: Mapping) -> bool:
    """Both counts within HOLD_TOL of their targets (relative; from the response rates against the target fractions)
    and neither factor at a bound."""
    try:
        on = abs(float(row['rate_on']) / float(row['frac_on_target']) - 1.0) <= HOLD_TOL
        off = abs(float(row['rate_off']) / float(row['frac_off_target']) - 1.0) <= HOLD_TOL
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False
    return bool(on and off and not _truthy(row.get('at_bound_thr')) and not _truthy(row.get('at_bound_apl')))


# ---------------------------------------------------------------------------
# the lock

# the entry's probe (as printed): per reading, the family's error, the SD of the nine settings' changes, the half-width
# over resampled flies (the median over the nine of half E143's 5 to 95 % interval) and the agreement with validation2's
# strength over the nine; E143's intervals_changes.csv statistic of each reading
PROBE: Dict[str, Tuple[Optional[float], float, float, Optional[float], str]] = {
    'megamat stage error, strength': (0.897, 0.012, 0.024, 0.25, 'megamat'),
    'megamat KC somata, all views': (1.002, 0.109, 0.017, 0.13, 'guard/kc_soma'),
    'validation2 somata, strength': (1.107, 0.051, 0.023, None, 'panel/validation2/validation2/on'),
    'validation2 somata, all views': (1.164, 0.053, 0.015, 0.82, 'guard/validation2/validation2/on'),
    "control mixtures' somata, strength": (0.748, 0.022, 0.047, 0.37, 'panel/mixtures/cmix/on'),
    "control mixtures' somata, all views": (2.238, 0.142, 0.018, 0.72, 'guard/mixtures/cmix/on'),
    'APL16 somata, APL on, strength': (1.049, 0.032, 0.036, 0.48, 'panel/apl16/apl16/on'),
    'APL16 somata, APL off, strength': (1.161, 0.022, 0.023, -0.68, 'panel/apl16/apl16/off'),
    "kiwi mixtures' somata, strength (beside)": (2.517, 0.155, 0.013, 0.80, 'beside/mixtures/kmix/on'),
}
PROBE_TOL = 0.005
CHANCES: Dict[str, str] = {
    'validation2_strength_reads_calyx': 'about 3 in 5', 'apl16_on_strength_reads_calyx': 'about 1 in 6',
    'apl16_off_strength_reads_calyx': 'about 1 in 6', 'a_heldout_sharing_reads_calyx': 'about 2 in 3',
    'two_readings_oppose': 'about 1 in 4', 'megamat_soma_sharing_agrees': 'about 1 in 2',
    'cost_is_the_additive_terms': 'about 2 in 3', 'averaged_input_fair_stand_in': 'about 2 in 3',
    'a1_verdict_turns_through_input_flies': 'about 1 in 3', 'source': "the planner's chances (the entry's)"}
CLASSES: Dict[str, str] = {
    'reads_calyx': '"reads the calyx": a held-out reading that is decided over the nine settings at pn_inhadd 1000',
    'decided': f'a reading over a set has a consistency of {DECIDED_MEDIAN:g} or more at the median split and '
               f'{DECIDED_MIN:g} or more at the least (the {LEAST_PERCENTILE:g}th percentile with more than '
               f'{SPLITS_ALL_MAX} splits)',
    'agree_oppose': f'two readings of different panels that both read the calyx agree if their agreement is '
                    f'{AGREE_MEDIAN:g} or more at the median resample and above 0 on {AGREE_SHARE:.0%} of the resamples; '
                    f'they oppose if it is -{AGREE_MEDIAN:g} or less and below 0 on {AGREE_SHARE:.0%}; otherwise unrelated',
    'places_pushes_silent': f'along a ladder, a reading places the factor if its lowest level is an interior one on '
                            f'{PLACES_SHARE:.0%} or more of the resamples of its flies, pushes if the lowest is one end on '
                            f'{PLACES_SHARE:.0%} or more, and is silent otherwise, or if the ladder moves it by less than '
                            'its spread as scored',
    'cost_additive': "along the additive term at the family's calyx, megamat's PN dendrites and PN boutons push it up, "
                     'and two or more of validation2, the control mixtures and the APL16 somata with APL on push it '
                     'down on strength',
    'fair_stand_in': "E147's: the population of model flies reads within the spread as scored of the wirings' mean "
                     "view at the lab's input",
    'stands_through_input_flies': "a change paired by model fly on T has the sign as scored and is beyond twice its "
                                  "standard error, the larger of that over input flies and that over wirings (E147's)",
    'no_class': "for a reading whose identity fails; a panel whose read-once check misses is read by each half's own "
                'reading alone; an unheld read is left out and counted',
}
OUTCOMES: Dict[str, str] = {
    'a': 'The panels agree on the calyx (about 1 in 3): readings of two or more panels read the calyx, one of them on '
         'strength at a held-out panel, and no two oppose.',
    'b': 'The panels oppose (about 1 in 4): two readings that read the calyx oppose.',
    'c': 'One panel only (about 1 in 4): one held-out panel reads the calyx on strength, and no other reading of '
         'another panel does.',
    'd': 'No held-out panel reads the calyx on strength (about 1 in 6).',
    'e': "The cost is the additive term's (about 2 in 3, beside).",
    'f': "Megamat's soma sharing agrees with a held-out reading that reads the calyx (about 1 in 2, beside).",
    'g': "The averaged input is not a fair stand-in at validation2's or a mixture's somata (about 1 in 3, beside).",
    'h': 'A scored verdict of A1 turns through the input flies (about 1 in 3, beside).',
    'i': 'An identity or a read-once check fails (about 1 in 5, beside).',
}
JUDGMENTS: Tuple[str, ...] = (
    "The 27 settings are E143's 19 read on all three held-out inputs (role 'setting', E135's left out), E145's three "
    "classed points (X, F, W; A1's is E136:A1) and E149's five picks; each is read on T, all eight beside where saved.",
    "A reading's value for a setting is the mean over T of each wiring's error (E143's), against a half's mean view in "
    "all the panel's flies' one-fly units; each half read by its own flies (the curve, noise and criterion), the "
    "read-once reading beside with E143's 0.02 check (the family's value against each half of the panel's first split).",
    "Validation2's flies are E134's six (fly_side_read: the largest odor set that six flies share, 15 odors); the "
    "mixtures as uploaded (E137's readings beside); APL16 with APL on 11 recordings, off 8.",
    "With more than SPLITS_ALL_MAX splits (APL16 on: 462) the halves are N_SEEDED seeded halves of 5 against 6 (hal's "
    "split_halves at SPLIT_SEED), and the least is the 5th percentile.",
    "The agreement between two readings over a set is Spearman rho of the settings' values (against all the flies, read "
    "once) on the two readings; its interval resamples both panels' flies jointly N_BOOT times (BOOT_SEED), the "
    "reference the resampled flies' mean view in all the flies' units.",
    "A ladder's 'lowest level' is the setting with the lowest value against the resampled flies; 'its spread as scored' "
    "is E136's spread of that panel (classes.json 'spreads', 'spreads_all_views' for all views).",
    "Megamat's pick at the panels (step 4) is a description: over the nine, the setting with the lowest megamat somata "
    "sharing against each megamat half (E148's settings views by each half's own reading), and its regret at each "
    "held-out reading that reads the calyx (E148's regret, from evaluation 0 = the family).",
    "The prediction per reading (in this lock, before any statistic) is mechanical: a reading is predicted to read the "
    "calyx where the probe's SD of the nine's changes is at least twice its half-width over resampled flies.",
)
HOLDS: Tuple[str, ...] = (
    'no olfsysm change; nothing fitted, searched or weighted; no setting chosen by a held-out panel',
    'no measure, class or yardstick changed: strength by odor alone chooses and gates',
    "validation2 read as a held-out panel; nothing chosen from E138's readings of it",
    "Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat "
    "flies; Yang's processed products only; no bouton region given an identity",
)
REVISIONS: Tuple[dict, ...] = ()


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    return {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
            'e136_classes': r / E136 / 'measure_strength' / 'classes.json', 'e136_fit_a1': r / E136 /
            'measure_strength' / 'fit_A1.json', 'e139_classes': r / E139 / 'classes.json',
            'e141_classes': r / E141 / 'classes.json', 'e143_lock': r / E143 / 'lock.json',
            'e143_intervals_changes': r / E143 / 'intervals_changes.csv', 'e145_classes': r / E145 / 'classes.json',
            'e147_classes': r / E147 / 'classes.json', 'e148_lock': r / E148 / 'lock.json',
            'e149_lock': r / E149 / 'lock.json', 'e149_classes': r / E149 / 'classes.json',
            'e149_score_panels': r / E149 / 'score_panels.csv'}


def file_record(path: Path) -> dict:
    p = Path(path).resolve()
    rel = str(p)
    for root, tag in ((H.shared_dir().resolve(), '<shared>'), (H.HERE.resolve(), '<repo>')):
        try:
            rel = f'{tag}/{p.relative_to(root)}'
            break
        except ValueError:
            continue
    return dict(path=rel, bytes=p.stat().st_size, sha256=_sha256(p))


def resolve(path: str) -> Path:
    if path.startswith('<shared>/'):
        return H.shared_dir() / path[len('<shared>/'):]
    if path.startswith('<repo>/'):
        return H.HERE / path[len('<repo>/'):]
    return Path(path)


def check_files(lock: Mapping) -> None:
    for name, e in lock['files'].items():
        got = _sha256(resolve(e['path']))
        if got != e['sha256']:
            raise ValueError(f"{name} ({e['path']}): sha256 {got[:12]} differs from the lock's {e['sha256'][:12]}")


def prediction() -> dict:
    """The prediction per reading (JUDGMENTS' rule) from the probe as printed, with the planner's chances."""
    per = {k: dict(sd_nine=v[1], half_width=v[2], reads_calyx=bool(v[1] >= 2 * v[2])) for k, v in PROBE.items()}
    return dict(per_reading=per, chances=CHANCES, rule="the probe's SD of the nine's changes at least twice its "
                                                         "half-width over resampled flies")


def lock_contents() -> dict:
    """The lock: part A's definitions (the panels, views, splits, settings, sets, ladders, readings, classes, outcomes,
    the prediction per reading) and part B's points and settings; 'input_flies' None until atlas's section is appended
    (`part_lock_input_flies`)."""
    e145l = json.loads((H.results_dir(E145) / 'E145_lock.json').read_text())
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, runner=RUNNER, part_b_module=PART_B_MODULE, planner=PLANNER,
        host=_host(), time=_now(), commits=H.code_commits(),
        entry='experiment_priorities.md item E150 (proposed and moved by viki 2026-11-28 12:13)',
        part_a=dict(panels={k: dict(input=v[0], role=v[1]) for k, v in PANELS.items()}, views=list(VIEWS),
                    splits=dict(all_up_to=SPLITS_ALL_MAX, seeded=N_SEEDED, seed=SPLIT_SEED),
                    settings=list(SETTINGS), sets={k: list(v) for k, v in SETS.items()},
                    ladders={k: [list(x) for x in v] for k, v in LADDERS.items()},
                    thresholds=dict(decided_median=DECIDED_MEDIAN, decided_min=DECIDED_MIN,
                                    least_percentile=LEAST_PERCENTILE, agree_median=AGREE_MEDIAN,
                                    agree_share=AGREE_SHARE, n_boot=N_BOOT, boot_seed=BOOT_SEED,
                                    places_share=PLACES_SHARE, check_tol=CHECK_TOL),
                    control_fall=float(e145l['yardsticks']['control_fall'])),
        part_b=dict(settings=list(PART_B_SETTINGS), inputs=list(PART_B_INPUTS),
                    input_panels={k: list(input_panel_names(k)) for k in PART_B_INPUTS},
                    n_input_flies=N_INPUT_FLIES, identity=dict(fly=IDENTITY_FLY, wiring=IDENTITY_WIRING),
                    input_variant=INPUT_VARIANT, hold_tol=HOLD_TOL,
                    points={str(s): [point_tag(p.setting, p.input, p.fly, p.wiring) for p in planned_points(s)]
                            for s in (5, 6)},
                    step7=[point_tag(s_, 'validation2', f, w) for s_ in STEP7_SETTINGS for w in T_WIRINGS
                           for f in input_fly_labels('validation2')],
                    step7_rule="only if validation2's somata on strength read the calyx (part A's class)"),
        probe={k: dict(family=v[0], sd_nine=v[1], half_width=v[2], agreement_v2_strength=v[3], statistic=v[4])
               for k, v in PROBE.items()}, probe_tol=PROBE_TOL,
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule='the first of (a) to (d) that applies; (e) to (i) beside',
        prediction=prediction(), judgments=list(JUDGMENTS), holds=list(HOLDS), revisions=list(REVISIONS),
        input_flies=None, files={k: file_record(v) for k, v in lock_files().items()}), default=str))


def _part_b_started() -> List[str]:
    """Part B's rows, claims or runs (any)."""
    found = [str(f) for f in results_dir().glob('reads_*.csv')]
    found += [str(d) for d in (results_dir() / 'claims').glob('*')] if (results_dir() / 'claims').is_dir() else []
    found += [str(d) for d in local_dir().glob('step[567]/*')]
    if archive_dir().is_dir():
        found += [str(d) for d in archive_dir().glob('step[567]/*')]
    return found


def part_lock() -> dict:
    """Writes the lock to results/.../lock.json and LOCK_COPY (commit the copy before any other part); once written it
    is kept (a different one is refused)."""
    lock = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        strip = lambda d: {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'input_flies',
                                                                   'revisions')}
        if strip(old) == strip(lock):
            return old
        raise RuntimeError(f'{LOCK_COPY.name} exists and differs: the lock is not rewritten')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name} before any other part', flush=True)
    return lock


def part_lock_input_flies() -> dict:
    """Appends atlas's part-B section (`E150_input_flies.lock_section()`) to the committed lock as 'input_flies', with a
    revision entry (time, host, commits, what), before any part-B read (PermissionError once a part-B row, claim or run
    exists); writes both copies (commit the copy before any part-B read). A lock that has the section is left as it is."""
    from experiments import E150_input_flies as IF
    lock = json.loads(LOCK_COPY.read_text())
    if lock.get('input_flies'):
        print(f'{LOCK_COPY.name} has the part-B section already', flush=True)
        return lock
    found = _part_b_started()
    if found:
        raise PermissionError(f'part B has begun ({found[:3]}): its lock section comes before any read')
    lock['input_flies'] = json.loads(json.dumps(IF.lock_section(), default=str))
    lock['revisions'] = list(lock.get('revisions') or []) + [dict(
        time=_now(), host=_host(), commits=H.code_commits(),
        what="part B's section (atlas's E150_input_flies.lock_section: the input flies of validation2 and the mixtures, "
             "E85's slope and reliabilities for each set of flies, each input fly's sha256), before any part-B read")]
    txt = json.dumps(lock, indent=1, default=str) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()} (the part-B section); commit {LOCK_COPY.name} before any part-B read',
          flush=True)
    return lock


def require_lock(part: str = 'A', copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; part 'B' also requires the 'input_flies' section. PermissionError otherwise."""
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
    if part == 'B' and not lock.get('input_flies'):
        raise PermissionError(f"{copy.name} has no part-B section yet (atlas's, --part lock_input_flies)")
    check_files(lock)
    lock['sha256'] = _sha256(copy)
    return lock


# ---------------------------------------------------------------------------
# step 0, part A and the score

def part_step0() -> dict:
    """Step 0 (no simulation): the identities (E143's table on strength by the size of a half, E149's panel table, the
    probe's rows, E147's reading of the APL16 somata through this score's path) and the prediction per reading."""
    raise NotImplementedError


def part_views() -> dict:
    """Part A's read: every saved setting's runs on the held-out inputs (on T, all eight beside where saved) read at the
    held-out panels' somata by all the flies and by each half of every split (each half's own reading), saved to
    results/.../views/."""
    raise NotImplementedError


def part_part_a() -> dict:
    """Part A's steps 1 to 4: the consistency of every reading over every set on every split; the panels against each
    other; the ladders; megamat's pick at the panels; part_a_classes.json ("reads the calyx", agree / oppose, places /
    pushes / silent, the additive term's cost)."""
    raise NotImplementedError


def part_score() -> dict:
    """The score: part A's classes and outcome letters, with part B's (atlas's `E150_input_flies.score_part_b`) once its
    reads are in."""
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'lock_input_flies', 'step0', 'views', 'part_a', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

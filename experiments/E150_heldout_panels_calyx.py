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

PROBE_FAMILY: Dict[str, Tuple[str, Tuple[str, str, str], str]] = {
    # reading -> (source, (input, panel, condition) or (views, stage, ''), measure)
    'megamat stage error, strength': ('views', ('strength', 'stage', ''), 'strength'),
    'megamat KC somata, all views': ('views', ('all', 'kc_soma', ''), 'all'),
    'validation2 somata, strength': ('panels', ('validation2', 'validation2', 'on'), 'strength'),
    'validation2 somata, all views': ('panels', ('validation2', 'validation2', 'on'), 'all'),
    "control mixtures' somata, strength": ('panels', ('mixtures', 'cmix', 'on'), 'strength'),
    "control mixtures' somata, all views": ('panels', ('mixtures', 'cmix', 'on'), 'all'),
    'APL16 somata, APL on, strength': ('panels', ('apl16', 'apl16', 'on'), 'strength'),
    'APL16 somata, APL off, strength': ('panels', ('apl16', 'apl16', 'off'), 'strength'),
    "kiwi mixtures' somata, strength (beside)": ('panels', ('mixtures', 'kmix', 'on'), 'strength'),
}


def probe_table() -> pd.DataFrame:
    """The entry's probe reproduced from saved tables: the family's error (E149's score_panels.csv and
    score_panels_all_views.csv, the mean over its eight wirings; megamat's from E149's score_views.csv, the wirings'
    mean views on T against all the flies), and over the nine at pn_inhadd 1000 the SD of their changes, the median of
    half their 5 to 95 % interval and the agreement with validation2's strength (E143's intervals_changes.csv)."""
    r = H.shared_dir() / 'results'
    ic = pd.read_csv(r / E143 / 'intervals_changes.csv')
    ic = ic[ic['setting'].isin(SETS['inhadd1000'])].drop_duplicates(['setting', 'statistic'])
    pan = {'strength': pd.read_csv(r / E149 / 'score_panels.csv'), 'all': pd.read_csv(r / E149 /
                                                                                       'score_panels_all_views.csv')}
    sv = pd.read_csv(r / E149 / 'score_views.csv')
    v2 = ic[ic['statistic'] == 'panel/validation2/validation2/on'].set_index('setting')['all_flies']
    rows = []
    for reading, (fam, sd9, hw, ag, stat) in PROBE.items():
        src, keyt, meas = PROBE_FAMILY[reading]
        if src == 'views':
            x = sv[(sv['name'] == 'family') & (sv['half'] == 'all') & (sv['wiring'] == 'common') &
                   (sv['views'] == keyt[0]) & (sv['pick'] == 'A1e46')]
            f = float(x[keyt[1]].iloc[0]) if len(x) else np.nan
        else:
            t = pan[meas]
            x = t[(t['arm'] == 'family') & (t['input'] == keyt[0]) & (t['panel'] == keyt[1]) &
                  (t['condition'] == keyt[2]) & t['wiring'].isin(list(WIRINGS))].drop_duplicates('wiring')
            f = float(x['error'].mean()) if len(x) == len(WIRINGS) else np.nan
        y = ic[ic['statistic'] == stat].set_index('setting')
        got_sd = float(np.std(y['all_flies'], ddof=1)) if len(y) == 9 else np.nan
        got_hw = float(np.median((y['hi'] - y['lo']) / 2)) if len(y) == 9 else np.nan
        got_ag = _rho(y['all_flies'].reindex(v2.index), v2) if ag is not None else None
        ok = all(abs(a - b) <= PROBE_TOL for a, b in ((f, fam), (got_sd, sd9), (got_hw, hw)) if b is not None)
        if ag is not None:
            ok = ok and abs(got_ag - ag) <= PROBE_TOL
        rows.append(dict(reading=reading, family=f, family_printed=fam, sd_nine=got_sd, sd_nine_printed=sd9,
                         half_width=got_hw, half_width_printed=hw, agreement_v2_strength=got_ag,
                         agreement_printed=ag, reproduced=bool(ok)))
    return pd.DataFrame(rows)


def e149_panel_identity() -> pd.DataFrame:
    """E149's panel table reproduced through this score's path: each E149 pick's per-wiring error at each held-out
    panel on T (E149's score_panels.csv, strength; score_panels_all_views.csv, all views) against this read's 'all'
    reading (part A's views), the largest difference."""
    r = H.shared_dir() / 'results'
    err = errors_table()
    rows = []
    for meas, f in (('strength', 'score_panels.csv'), ('all', 'score_panels_all_views.csv')):
        t = pd.read_csv(r / E149 / f)
        for key in PANELS:
            st, pan, cond = key.split('/')
            for name in E149_PICKS:
                x = t[(t['arm'] == name) & (t['panel'] == pan) & (t['condition'] == cond) &
                      t['wiring'].isin(list(T_WIRINGS))].drop_duplicates('wiring').set_index('wiring')['error']
                y = err[(err['name'] == name) & (err['key'] == key) & (err['reading'] == 'all') &
                        err['wiring'].isin(list(T_WIRINGS))].set_index('wiring')[meas]
                y.index = y.index.astype(str)
                d = (x - y.reindex(x.index)).abs()
                rows.append(dict(view=meas, key=key, name=name, n=int(d.notna().sum()),
                                 max_abs_diff=float(d.max()) if d.notna().any() else np.nan))
    return pd.DataFrame(rows)


def part_step0() -> dict:
    """Step 0 (no simulation): the probe reproduced from saved tables (step0_probe.csv); E149's panel table reproduced
    through this score's path once part A's views exist (step0_e149_panels.csv); the prediction per reading
    (prediction.json, the lock's, written before any statistic). E143's table by the size of a half and E147's reading
    of the APL16 somata through this path are not reproduced here (step0.json says so)."""
    lock = require_lock()
    probe = probe_table()
    _write_csv(probe, 'step0_probe.csv')
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], written=_now(), host=_host(), from_lock=lock.get('sha256')))
    rec = dict(part='step0', probe_reproduced=bool(probe['reproduced'].all()),
               probe_not_reproduced=probe.loc[~probe['reproduced'], 'reading'].tolist(), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'),
               not_reproduced_here=["E143's table by the size of a half (count_consistency.csv)",
                                    "E147's reading of the APL16 somata through this score's path"])
    if (views_dir() / 'errors.parquet').exists():
        e = e149_panel_identity()
        _write_csv(e, 'step0_e149_panels.csv')
        rec['e149_panels_max_abs_diff'] = float(e['max_abs_diff'].max())
        rec['e149_panels_reproduced'] = bool(e['max_abs_diff'].max() <= 1e-9)
    _write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock)
    return rec


# ---------------------------------------------------------------------------
# part A: the panels' flies, splits and the read of every setting's somata

INPUT_KEYS: Dict[str, Tuple[str, ...]] = {'validation2': ('kc_soma/validation2/on',),
                                          'mixtures': ('kc_soma/cmix/on', 'kc_soma/kmix/on'),
                                          'apl16': ('kc_soma/apl16/on', 'kc_soma/apl16/off')}
HELDOUT_INPUTS: Tuple[str, ...] = tuple(INPUT_KEYS)
# E136's spreads as scored, by key (classes.json 'spreads' for strength, beside.spreads_all_views for all views)
SPREAD_KEY = {'kc_soma/validation2/on': 'validation2/validation2/on', 'kc_soma/cmix/on': 'mixtures/cmix/on',
              'kc_soma/apl16/on': 'apl16/apl16/on', 'kc_soma/apl16/off': 'apl16/apl16/off',
              'kc_soma/kmix/on': 'mixtures/kmix/on'}
_POP: Dict[str, object] = {}


def panel_population(key: str):
    """viki's recorded population of a held-out panel's somata (all its flies), cached."""
    from kcq import stage_readings as R
    if key not in _POP:
        st, pan, cond = key.split('/')
        fl = R.fly_side(st, pan, cond)
        if fl is None:
            raise RuntimeError(f'no recorded {key}')
        _POP[key] = fl
    return _POP[key]


def panel_flies(key: str) -> List[str]:
    """The flies a held-out panel is read against, in the reference's order (E134's `fly_side_read`: validation2's six
    on its largest shared odor set, every other panel all its flies)."""
    from experiments import E134_population_baseline as B
    fp, _ = B.fly_side_read(panel_population(key))
    return [str(f.name) for f in fp]


def panel_splits(key: str, n: Optional[int] = None) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Every split of a panel's flies (E143's `stage_splits`) where there are at most SPLITS_ALL_MAX of them, otherwise
    N_SEEDED seeded halves (hal's `split_halves`, SPLIT_SEED)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from kcq import population_fit as PF
    n = len(panel_flies(key)) if n is None else int(n)
    sp = E143m.stage_splits(n)
    if len(sp) <= SPLITS_ALL_MAX:
        return sp
    return [(tuple(sorted(int(i) for i in a)), tuple(sorted(int(i) for i in b)))
            for a, b in PF.split_halves(n, N_SEEDED, SPLIT_SEED)]


def sub_name(idx: Sequence[int]) -> str:
    return 'sub:' + '-'.join(str(int(i)) for i in sorted(idx))


def key_subsets(key: str, n: Optional[int] = None) -> List[Tuple[int, ...]]:
    """Every half of every split of a panel's flies, once each, in order."""
    out: List[Tuple[int, ...]] = []
    for a, b in panel_splits(key, n):
        for h in (a, b):
            if h not in out:
                out.append(h)
    return out


def setting_runs(name: str, inp: str) -> Dict[str, object]:
    """A saved setting's runs on a held-out input on T: E143's settings by E143's `setting_runs`, E145's classed points
    by E145's `cell_loader`, E149's picks by E149's `load_read`."""
    from types import SimpleNamespace
    if name.startswith('E145_'):
        from experiments import E145_score as S
        load = S.cell_loader(name.split('_', 1)[1])
        return {w: r for w in T_WIRINGS for r in [load(SimpleNamespace(panel=inp, wiring=w, half=None))]
                if r is not None}
    if name.startswith('E149_'):
        from experiments import E149_two_view_picks as E149m
        p = E149m.picks()[name.split('_', 1)[1]]
        return {w: r for w in T_WIRINGS
                for r in [E149m.load_read(E149m.Point(E149m.pick_step(p), p.name, inp, w))] if r is not None}
    from experiments import E143_megamat_fly_sampling as E143m
    return E143m.setting_runs(E143m.SETTING_BY_NAME[name], inp, T_WIRINGS)


def views_dir() -> Path:
    d = results_dir() / 'views'
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_input(name: str, inp: str, runs: Mapping[str, object], lock: Optional[Mapping] = None
               ) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """One setting's runs on one held-out input read at each of the input's panel keys: by all the flies (its parts,
    the views, kept: rows name, wiring, key, part, entry, value) and by each half of every split read by its own flies
    (its view errors against that half's mean in all the flies' one-fly units: rows name, wiring, key, reading, and one
    column per view; reading 'all' is against all the flies, read once)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E143_megamat_fly_sampling as E143m
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    lock = lock if lock is not None else R.require_lock()
    keys = INPUT_KEYS[inp]
    flies = {k: panel_flies(k) for k in keys}
    subs = {k: key_subsets(k) for k in keys}
    n_groups = max(len(v) for v in subs.values())
    parts, errs = [], []
    for w, run in runs.items():
        for j in [None] + list(range(n_groups)):
            if j is None:
                cache = R.FlyCache()
            else:
                fixed = {}
                for k in keys:
                    st, pan, cond = k.split('/')
                    if j < len(subs[k]):
                        fixed[(st, pan, cond)] = R.subset_flies(panel_population(k), [flies[k][i] for i in subs[k][j]])
                    for c in R.CONDITIONS:
                        fixed.setdefault((st, pan, c), None)
                cache = R.FlyCache(fixed=fixed, fallback=False)
            rd = R.read_run(run, stages=['kc_soma'], lock=lock, flies=cache, seed_index=F.seed_index(w))
            for k in keys:
                if j is not None and j >= len(subs[k]):
                    continue
                st, pan, cond = k.split('/')
                pop = rd.populations.get((st, pan, cond))
                if pop is None:
                    continue
                ref = E143m._reference(k, list(pop.values.columns))
                v = PF.reference_views(pop, ref)
                if j is None:
                    for q, x in v.items():
                        if q in ref.parts:
                            parts.append(pd.DataFrame(dict(name=name, wiring=w, key=k, part=q, entry=list(x.index),
                                                           value=x.to_numpy(dtype=float))))
                    sc = PF.score_views(v, ref)
                    reading = 'all'
                else:
                    sub = PF.subset_reference(ref, [flies[k][i] for i in subs[k][j]], keep_units=True)
                    sc = PF.score_views(v, sub)
                    reading = sub_name(subs[k][j])
                errs.append(dict(name=name, wiring=w, key=k, reading=reading, strength=sc.views.get('strength'),
                                 sharing=sc.views.get('sharing'), breadth=sc.views.get('breadth'), all=sc.error))
    return (pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()), pd.DataFrame(errs)


def _views_job(job: Tuple[str, str]) -> dict:
    from experiments import E143_megamat_fly_sampling as E143m
    name, inp = job
    out = local_dir('views_chunks')
    pp, ep = out / f'{name.replace(":", "__")}__{inp}_parts.parquet', out / f'{name.replace(":", "__")}__{inp}_errors.parquet'
    if pp.exists() and ep.exists():
        return dict(name=name, input=inp, status='saved before')
    t0 = time.time()
    runs = setting_runs(name, inp)
    if len(runs) < len(T_WIRINGS):
        return dict(name=name, input=inp, status=f'only {sorted(runs)} on T')
    with E143m.views_at(views_dir()):
        parts, errs = read_input(name, inp, runs)
    parts.to_parquet(pp, index=False)
    errs.to_parquet(ep, index=False)
    return dict(name=name, input=inp, status='read', seconds=round(time.time() - t0, 1))


def part_views(jobs: int = 1) -> dict:
    """Part A's read: every saved setting's runs on the held-out inputs (on T) read at the held-out panels' somata by all
    the flies and by each half of every split (each half's own reading), resumable per setting and input in
    outputs/.../views_chunks/, written to results/.../views/parts.parquet and errors.parquet with a summary."""
    lock = require_lock()
    commits = {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}
    t0 = time.time()
    todo = [(n, i) for n in SETTINGS for i in HELDOUT_INPUTS]
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            rows = list(pool.imap_unordered(_views_job, todo))
    else:
        rows = [_views_job(j) for j in todo]
    out = local_dir('views_chunks')
    for kind in ('parts', 'errors'):
        fs = sorted(out.glob(f'*_{kind}.parquet'))
        if fs:
            df = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
            for c in ('name', 'wiring', 'key') + (('part', 'entry') if kind == 'parts' else ('reading',)):
                df[c] = df[c].astype(str).astype('category')
            df.to_parquet(views_dir() / f'{kind}.parquet', index=False, compression='zstd')
    rec = dict(part='views', jobs=rows, n=len(rows), missing=[r for r in rows if not str(r['status']).startswith(
        ('read', 'saved'))], seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
        lock_sha256=lock.get('sha256'), **commits)
    _write_json(views_dir() / 'summary.json', rec)
    return rec


# ---------------------------------------------------------------------------
# part A's values and steps

_ERR: Dict[str, pd.DataFrame] = {}


def errors_table() -> pd.DataFrame:
    if 'e' not in _ERR:
        _ERR['e'] = pd.read_parquet(views_dir() / 'errors.parquet')
    return _ERR['e']


def setting_values(err: pd.DataFrame, key: str, reading: str, view: str, names: Sequence[str]) -> pd.Series:
    """Each setting's value at a panel key, reading and view: the mean over T of each wiring's error (NaN unless all
    four are read)."""
    x = err[(err['key'] == key) & (err['reading'] == reading) & err['wiring'].isin(list(T_WIRINGS))]
    g = x.groupby('name', observed=True)[view].agg(['mean', 'count'])
    out = {}
    for n in names:
        out[n] = float(g.loc[n, 'mean']) if n in g.index and int(g.loc[n, 'count']) == len(T_WIRINGS) else np.nan
    return pd.Series(out)


def _rho(a, b) -> float:
    from scipy import stats
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3 or np.std(a[ok]) == 0 or np.std(b[ok]) == 0:
        return np.nan
    return float(stats.spearmanr(a[ok], b[ok])[0])


def least(rho: Sequence[float]) -> float:
    """The least consistency over splits: the minimum, or the LEAST_PERCENTILE-th percentile with more than
    SPLITS_ALL_MAX splits."""
    r = np.asarray(rho, dtype=float)
    r = r[np.isfinite(r)]
    if not len(r):
        return np.nan
    return float(np.percentile(r, LEAST_PERCENTILE)) if len(r) > SPLITS_ALL_MAX else float(r.min())


def decided(rho: Sequence[float]) -> bool:
    r = np.asarray(rho, dtype=float)
    r = r[np.isfinite(r)]
    return bool(len(r) and np.median(r) >= DECIDED_MEDIAN and least(r) >= DECIDED_MIN)


def step1_consistency(err: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Part A, step 1: per panel key, view, set and split the consistency (rho over the set's settings between their
    values against half a, each half read by its own flies, and against half b); the summary with "decided"."""
    rows = []
    for key in PANELS:
        sp = panel_splits(key)
        for view in VIEWS:
            for i, (a, b) in enumerate(sp):
                va = setting_values(err, key, sub_name(a), view, SETTINGS)
                vb = setting_values(err, key, sub_name(b), view, SETTINGS)
                for s, names in SETS.items():
                    rows.append(dict(key=key, view=view, set=s, split=i, rho=_rho(va[list(names)], vb[list(names)])))
    df = pd.DataFrame(rows)
    summ = []
    for (key, view, s), g in df.groupby(['key', 'view', 'set'], sort=False):
        summ.append(dict(key=key, view=view, set=s, n_splits=int(g['rho'].notna().sum()),
                         median=float(np.nanmedian(g['rho'])) if g['rho'].notna().any() else np.nan,
                         least=least(g['rho']), decided=decided(g['rho'])))
    return df, pd.DataFrame(summ)


def _boot_side(key: str, parts: pd.DataFrame, names: Sequence[str]):
    """E143's Side of a held-out key from the saved parts (rows (name, wiring) on T) and the flies' table."""
    from experiments import E143_megamat_fly_sampling as E143m
    with E143m.views_at(views_dir()):
        ft = pd.read_parquet(E143m.flies_path(key))
    m = parts[(parts['key'] == key) & parts['name'].isin(list(names)) & parts['wiring'].isin(list(T_WIRINGS))]
    m = pd.DataFrame(dict(setting=m['name'].astype(str), wiring=m['wiring'].astype(str), part=m['part'].astype(str),
                          entry=m['entry'].astype(str), value=m['value'].astype(float)))
    return E143m.side_from_tables(key, ft, m)


def resampled_values(key: str, view: str, parts: pd.DataFrame, names: Sequence[str], draws: np.ndarray) -> np.ndarray:
    """Resamples x names: each setting's value (the mean over T of each wiring's error, read once) against each resample
    of the panel's flies (`draws`: resamples x flies, drawn with replacement), in all the flies' units."""
    from experiments import E143_megamat_fly_sampling as E143m
    sd = _boot_side(key, parts, names)
    vs = None if view == 'all' else (view,)
    e = E143m.side_errors(sd, E143m.boot_weights(len(sd.flies), draws), vs, 'error')
    v = E143m.values_of(e, sd.rows, T_WIRINGS)
    return np.column_stack([v[n].to_numpy() if n in v.columns else np.full(len(draws), np.nan) for n in names])


def draws_for(n: int, rng) -> np.ndarray:
    return rng.integers(0, n, size=(N_BOOT, n))


def read_once_values(key: str, view: str, parts: pd.DataFrame, names: Sequence[str],
                     subsets: Sequence[Sequence[int]]) -> np.ndarray:
    """Subsets x names: each setting's value against each subset of the panel's flies, read once (all the flies'
    reading, the subset's mean the reference)."""
    from experiments import E143_megamat_fly_sampling as E143m
    sd = _boot_side(key, parts, names)
    vs = None if view == 'all' else (view,)
    e = E143m.side_errors(sd, E143m.half_weights(len(sd.flies), [list(s) for s in subsets]), vs, 'error')
    v = E143m.values_of(e, sd.rows, T_WIRINGS)
    return np.column_stack([v[n].to_numpy() if n in v.columns else np.full(len(subsets), np.nan) for n in names])


def read_once_check2(err: pd.DataFrame, parts: pd.DataFrame) -> pd.DataFrame:
    """E143's read-once check per panel key: the family's strength value against each half of the panel's first split,
    read once against each half's own reading, within CHECK_TOL."""
    rows = []
    for key in PANELS:
        a, b = panel_splits(key)[0]
        once = read_once_values(key, 'strength', parts, ['family'], [a, b])[:, 0]
        for h, o in zip((a, b), once):
            own = float(setting_values(err, key, sub_name(h), 'strength', ['family'])['family'])
            rows.append(dict(key=key, half=sub_name(h), own=own, once=float(o), diff=abs(own - float(o)),
                             passed=bool(abs(own - float(o)) <= CHECK_TOL)))
    return pd.DataFrame(rows)


MEGAMAT_READINGS: Tuple[str, ...] = ('megamat/kc_soma/sharing', 'megamat/stage_error/strength')


def megamat_values(reading: str, names: Sequence[str], weights: Optional[Mapping[str, np.ndarray]] = None
                   ) -> np.ndarray:
    """References x names: megamat's soma sharing or the megamat stage error on strength for each saved setting E148's
    settings views hold (read once, the mean over T; NaN for a name E148 did not read), against all the flies or
    against `weights` (per stage, references x flies)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    stages = ('kc_soma',) if reading.endswith('sharing') else tuple(M.LOSS_STAGES)
    view = ('sharing',) if reading.endswith('sharing') else ('strength',)
    per = []
    rows = None
    for st in stages:
        sd = M._side(M.SETTINGS_CELL, st, 'all', 'T')
        n = len(sd.flies)
        W = weights[st] if weights is not None else E143m.half_weights(n, [tuple(range(n))])
        e = pd.DataFrame(M.view_errors(sd, W, view), columns=sd.rows)
        rows = e.columns if rows is None else rows.intersection(e.columns, sort=False)
        per.append(e)
    E = np.sqrt(np.mean([p[rows].to_numpy() ** 2 for p in per], axis=0))
    v = E143m.values_of(E, rows, T_WIRINGS)
    return np.column_stack([v[f'settings:{n}'].to_numpy() if f'settings:{n}' in v.columns else np.full(len(v), np.nan)
                            for n in names])


def cal_pattern(names: Sequence[str]) -> pd.Series:
    """Each saved setting's calibrated pattern part on the APL16 input as its own experiment scored it (the mean over T
    of the wirings' cal_pattern in score_apl16.csv): E136's arms, E139's and E141's variants, E145's and E149's points."""
    r = H.shared_dir() / 'results'
    tabs = [(r / E136 / 'measure_strength' / 'score_apl16.csv', 'arm', 'E136:'),
            (r / E139 / 'score_apl16.csv', 'variant', 'E139:'), (r / E141 / 'score_apl16.csv', 'variant', 'E141:'),
            (r / E145 / 'score_apl16.csv', 'arm', ''), (r / E149 / 'score_apl16.csv', 'arm', '')]
    vals: Dict[str, float] = {}
    for path, col, prefix in tabs:
        if not path.exists():
            continue
        d = pd.read_csv(path)
        d = d[d['wiring'].isin(list(T_WIRINGS))]
        for arm, x in d.groupby(col):
            nm = 'family' if arm == 'family' else f'{prefix}{arm}'
            if len(x) >= len(T_WIRINGS) and nm not in vals:
                vals[nm] = float(x.drop_duplicates('wiring')['cal_pattern'].mean())
    return pd.Series({n: vals.get(n, np.nan) for n in names})


def readings_list() -> List[str]:
    """Every reading of step 2: each panel key's views, megamat's two, and the calibrated pattern part."""
    return [f'{k}|{v}' for k in PANELS for v in VIEWS] + list(MEGAMAT_READINGS) + ['apl16/cal_pattern']


def panel_of(reading: str) -> str:
    """A reading's panel (APL16 with APL on and off one panel; megamat one; the pattern part its own)."""
    if reading.startswith('megamat/'):
        return 'megamat'
    if reading == 'apl16/cal_pattern':
        return 'apl16_effect'
    return reading.split('|')[0].split('/')[1]


def all_flies_values(reading: str, err: pd.DataFrame, names: Sequence[str]) -> pd.Series:
    if reading.startswith('megamat/'):
        return pd.Series(megamat_values(reading, names)[0], index=list(names))
    if reading == 'apl16/cal_pattern':
        return cal_pattern(names)
    key, view = reading.split('|')
    return setting_values(err, key, 'all', view, names)


def boot_values(reading: str, parts: pd.DataFrame, names: Sequence[str], seed: int = BOOT_SEED) -> Optional[np.ndarray]:
    """N_BOOT x names: a reading's values against resamples of its panel's flies (the rng seeded per panel, so that two
    readings of one panel share their resamples and two panels' are drawn jointly on one index); None for the
    calibrated pattern part (no flies are resampled)."""
    from experiments import E148_megamat_other_views as M
    pan = panel_of(reading)
    rng = np.random.default_rng(seed + sum(ord(c) for c in pan))
    if reading == 'apl16/cal_pattern':
        return None
    if reading.startswith('megamat/'):
        stages = ('kc_soma',) if reading.endswith('sharing') else tuple(M.LOSS_STAGES)
        w = {}
        for st in stages:
            n = len(M.stage_flies(st).flies)
            from experiments import E143_megamat_fly_sampling as E143m
            w[st] = E143m.boot_weights(n, draws_for(n, rng))
        return megamat_values(reading, names, w)
    key, view = reading.split('|')
    return resampled_values(key, view, parts, names, draws_for(len(panel_flies(key)), rng))


def halves_values(err: pd.DataFrame, key: str, view: str, names: Sequence[str]) -> np.ndarray:
    """Halves x names: each setting's value against each half of every split of a panel's flies (`key_subsets`), each
    half read by its own flies, in all the flies' units: the draws of a panel whose read-once check misses (outcome (i):
    "that panel is read by each half's own reading, on the splits that it has")."""
    return np.vstack([setting_values(err, key, sub_name(h), view, names).to_numpy() for h in key_subsets(key)])


def reading_draws(reading: str, err: pd.DataFrame, parts: pd.DataFrame, names: Sequence[str],
                  halves_keys: Sequence[str] = ()) -> Tuple[Optional[np.ndarray], str]:
    """A reading's draws (draws x names) and their kind: 'halves' for a held-out key in `halves_keys` (its read-once
    check missed), 'resamples' (N_BOOT, read once) otherwise, 'none' for the calibrated pattern part (no flies)."""
    if reading == 'apl16/cal_pattern':
        return None, 'none'
    if not reading.startswith('megamat/'):
        key, view = reading.split('|')
        if key in halves_keys:
            return halves_values(err, key, view, names), 'halves'
    return boot_values(reading, parts, names), 'resamples'


def pair_index(na: Optional[int], nb: Optional[int], kinds: Tuple[str, str]) -> List[Tuple[int, int]]:
    """The joint draws of two readings of different panels: resamples with resamples pair by index (each draw resamples
    both panels' flies); where either is read by halves, every combination of the two panels' draws if there are at
    most N_BOOT of them, else N_BOOT draws pairing draw k mod n_a with draw k mod n_b; a reading without flies (None) is
    its one value."""
    na_, nb_ = na or 1, nb or 1
    if kinds[0] == kinds[1] == 'resamples':
        return [(k, k) for k in range(min(na_, nb_))]
    if na_ * nb_ <= N_BOOT:
        return [(i, j) for i in range(na_) for j in range(nb_)]
    return [(k % na_, k % nb_) for k in range(N_BOOT)]


def step2_agreement(err: pd.DataFrame, parts: pd.DataFrame, halves_keys: Sequence[str] = ()) -> pd.DataFrame:
    """Part A, step 2: the agreement of every pair of readings of different panels (rho over the set between the
    settings' values against all the flies) over the nine and over all 27, with the median and the shares above and
    below 0 over their joint draws (`pair_index`: N_BOOT joint resamples of both panels' flies, read once; a panel in
    `halves_keys` by its halves, each read by its own flies)."""
    rows = []
    rl = readings_list()
    for sname in ('inhadd1000', 'all'):
        names = list(SETS[sname])
        full = {r: all_flies_values(r, err, names) for r in rl}
        draws = {r: reading_draws(r, err, parts, names, halves_keys) for r in rl}
        for i, a in enumerate(rl):
            for b in rl[i + 1:]:
                if panel_of(a) == panel_of(b):
                    continue
                (da, ka), (db, kb) = draws[a], draws[b]
                rb = []
                for ia, ib in pair_index(None if da is None else len(da), None if db is None else len(db), (ka, kb)):
                    xa = da[ia] if da is not None else full[a].to_numpy()
                    xb = db[ib] if db is not None else full[b].to_numpy()
                    rb.append(_rho(xa, xb))
                rb = np.asarray(rb, dtype=float)
                rows.append(dict(set=sname, a=a, b=b, draws_a=ka, draws_b=kb, n_draws=len(rb),
                                 rho=_rho(full[a], full[b]),
                                 median=float(np.nanmedian(rb)) if np.isfinite(rb).any() else np.nan,
                                 share_above=float(np.mean(rb[np.isfinite(rb)] > 0)) if np.isfinite(rb).any() else np.nan,
                                 share_below=float(np.mean(rb[np.isfinite(rb)] < 0)) if np.isfinite(rb).any() else np.nan,
                                 n=int(full[a].notna().mul(full[b].notna()).sum())))
    return pd.DataFrame(rows)


def agreement_class(r: Mapping) -> str:
    """"agree", "oppose" or "unrelated" (the entry's)."""
    m, up, dn = r.get('median'), r.get('share_above'), r.get('share_below')
    if m is None or not np.isfinite(m):
        return 'unrelated'
    if m >= AGREE_MEDIAN and up >= AGREE_SHARE:
        return 'agree'
    if m <= -AGREE_MEDIAN and dn >= AGREE_SHARE:
        return 'oppose'
    return 'unrelated'


def spread_as_scored(reading: str) -> Optional[float]:
    """E136's spread of a reading as scored: the panel's 'spreads' (strength) or 'spreads_all_views' (all views), a
    megamat stage's likewise; None for sharing and breadth (no spread is scored on them)."""
    cl = json.loads((H.results_dir(E136) / 'measure_strength' / 'classes.json').read_text())
    if reading.startswith('megamat/'):
        st = reading.split('/')[1]
        return float(cl['spreads'].get(st)) if st in cl['spreads'] else None
    key, view = reading.split('|')
    k = SPREAD_KEY.get(key)
    if view == 'strength':
        return float(cl['spreads'][k]) if k in cl['spreads'] else None
    if view == 'all':
        sa = cl['beside']['spreads_all_views']
        return float(sa[k]) if k in sa else None
    return None


def ladder_class(boot: np.ndarray, full: np.ndarray, spread: Optional[float]) -> dict:
    """A reading along a ladder: the share of resamples whose lowest level is an interior one, the low end or the high
    end; "places" (interior on PLACES_SHARE or more), "pushes" (one end on PLACES_SHARE or more; 'down' the low end,
    'up' the high end) or "silent" (otherwise, or when the ladder moves the reading by less than its spread)."""
    ok = np.isfinite(boot).all(axis=1)
    b = boot[ok]
    if not len(b):
        return dict(cls='silent', reason='no resample')
    arg = np.argmin(b, axis=1)
    n = b.shape[1]
    lo, hi = float(np.mean(arg == 0)), float(np.mean(arg == n - 1))
    interior = 1.0 - lo - hi
    rng = float(np.nanmax(full) - np.nanmin(full))
    rec = dict(share_interior=interior, share_low=lo, share_high=hi, range=rng, spread=spread,
               lowest_all_flies=int(np.nanargmin(full)))
    if spread is not None and rng < spread:
        return dict(rec, cls='silent', reason='moves less than its spread')
    if interior >= PLACES_SHARE:
        return dict(rec, cls='places')
    if lo >= PLACES_SHARE:
        return dict(rec, cls='pushes', direction='down')
    if hi >= PLACES_SHARE:
        return dict(rec, cls='pushes', direction='up')
    return dict(rec, cls='silent')


LADDER_READINGS_BESIDE: Tuple[str, ...] = ('megamat/pn_dendrite/strength', 'megamat/pn_bouton/strength',
                                           'megamat/kc_claw/strength', 'megamat/kc_soma/strength')


def megamat_stage_values(stage: str, names: Sequence[str], weights: Optional[np.ndarray] = None) -> np.ndarray:
    """References x names: one megamat stage's strength error per saved setting (E148's settings views, read once, the
    mean over T)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    sd = M._side(M.SETTINGS_CELL, stage, 'all', 'T')
    n = len(sd.flies)
    W = weights if weights is not None else E143m.half_weights(n, [tuple(range(n))])
    v = E143m.values_of(M.view_errors(sd, W, ('strength',)), sd.rows, T_WIRINGS)
    return np.column_stack([v[f'settings:{x}'].to_numpy() if f'settings:{x}' in v.columns else np.full(len(v), np.nan)
                            for x in names])


def step3_ladders(err: pd.DataFrame, parts: pd.DataFrame, halves_keys: Sequence[str] = ()) -> pd.DataFrame:
    """Part A, step 3: every held-out reading and megamat's four stages (on strength, beside) along the additive term
    and along the dose: `ladder_class` over N_BOOT resamples of the panel's (stage's) flies, read once, or, for a panel
    in `halves_keys`, over its halves, each read by its own flies."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    rows = []
    for lad, steps in LADDERS.items():
        names = [s for s, _ in steps]
        for reading in [f'{k}|{v}' for k in PANELS for v in VIEWS] + list(LADDER_READINGS_BESIDE):
            if reading.startswith('megamat/'):
                st = reading.split('/')[1]
                n = len(M.stage_flies(st).flies)
                rng = np.random.default_rng(BOOT_SEED + sum(ord(c) for c in st))
                boot = megamat_stage_values(st, names, E143m.boot_weights(n, draws_for(n, rng)))
                full = megamat_stage_values(st, names)[0]
            else:
                boot, kind = reading_draws(reading, err, parts, names, halves_keys)
                full = setting_values(err, reading.split('|')[0], 'all', reading.split('|')[1], names).to_numpy()
            c = ladder_class(boot, full, spread_as_scored(reading))
            rows.append(dict(ladder=lad, reading=reading, draws='halves' if reading.split('|')[0] in halves_keys else
                             'resamples', n_draws=int(len(boot)), levels=json.dumps([lv for _, lv in steps]),
                             values=json.dumps([float(x) for x in full]), **c))
    return pd.DataFrame(rows)


def fit_point_factors() -> pd.DataFrame:
    """The nine fit points' factors: pn_inhadd (absolute), APL->bouton and KC-KC (x the family's): E136's A1 at its
    classed point, E145's classed points, E149's picks."""
    from experiments import E136_stage_population_fit as F
    from experiments import E145_stage_fit_replication as E
    from experiments import E149_two_view_picks as E149m
    rows = []
    with E.e136() as F0:
        z = F0.fitted_z('A1')
    rows.append(dict(name='E136:A1', **_factors(F, z)))
    for c in ('X', 'F', 'W'):
        rec = E.fit_record(c)
        rows.append(dict(name=f'E145_{c}', **_factors(F, rec.get('classed_z') or rec.get('best_z'))))
    for k, p in E149m.picks().items():
        if p.loss in ('L1', 'L0'):
            rows.append(dict(name=f'E149_{k}', **_factors(F, p.z)))
    return pd.DataFrame(rows)


def _factors(F, z: Mapping[str, float]) -> dict:
    pn = F.pn_norm_kws(z)
    return dict(pn_inhadd=pn.get('pn_inhadd', 31.4088), aplpn=float(np.exp(z.get('aplpn', 0.0))),
                kckc=float(np.exp(z.get('kckc', 0.0))))


def fit_points_table(err: pd.DataFrame) -> pd.DataFrame:
    """Over the nine fit points (a description): each held-out reading's change from the family (against all the flies,
    read once) and its rho with pn_inhadd, the APL->bouton factor and the KC-KC factor."""
    fp = fit_point_factors().set_index('name')
    names = list(fp.index)
    rows = []
    for key in PANELS:
        for view in VIEWS:
            v = setting_values(err, key, 'all', view, names + ['family'])
            ch = v[names] - v['family']
            rows.append(dict(reading=f'{key}|{view}', **{f'rho_{f}': _rho(ch, fp[f]) for f in ('pn_inhadd', 'aplpn',
                                                                                              'kckc')},
                             changes=json.dumps({n: float(ch[n]) for n in names})))
    return pd.DataFrame(rows)


def step4_megamat_pick(err: pd.DataFrame, reads_calyx: Mapping[str, Mapping[str, bool]]) -> pd.DataFrame:
    """Part A, step 4 (a description): over the nine, the setting megamat's soma sharing puts lowest against each half
    of E136's split (E148's settings views, each half by its own reading), and its regret at each held-out reading that
    reads the calyx ((the pick's value - the nine's lowest) / (the family's - the nine's lowest), against all the
    flies, read once)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    names = list(SETS['inhadd1000'])
    rows = []
    for half, idx in M.e136_halves('kc_soma').items():
        sd = M._side(M.SETTINGS_CELL, 'kc_soma', M.sub_name(idx), 'T')
        v = E143m.values_of(M.view_errors(sd, E143m.half_weights(len(sd.flies), [idx]), ('sharing',)), sd.rows,
                            T_WIRINGS).iloc[0]
        vals = pd.Series({n: float(v.get(f'settings:{n}', np.nan)) for n in names})
        pick = str(vals.idxmin())
        for key, views in reads_calyx.items():
            for view, ok in views.items():
                if not ok:
                    continue
                x = setting_values(err, key, 'all', view, names + ['family'])
                lo = float(x[names].min())
                den = float(x['family'] - lo)
                rows.append(dict(megamat_half=half, pick=pick, reading=f'{key}|{view}', pick_value=float(x[pick]),
                                 lowest=lo, lowest_setting=str(x[names].idxmin()), family=float(x['family']),
                                 regret=float((x[pick] - lo) / den) if den > 0 else np.nan))
        if not any(any(v.values()) for v in reads_calyx.values()):
            rows.append(dict(megamat_half=half, pick=pick, reading='none reads the calyx'))
    return pd.DataFrame(rows)


def part_a_classes(summ: pd.DataFrame, agree: pd.DataFrame, ladders: pd.DataFrame, check: pd.DataFrame) -> dict:
    """Part A's classes and outcome letters: "reads the calyx" per held-out key and view (decided over the nine),
    agree / oppose among readings of different panels that both read it, megamat's soma sharing against them, the
    ladders' classes, the additive term's cost, the read-once checks; (a) to (d) as the first that applies, (e), (f)
    and (i) beside (part B gives (g) and (h))."""
    s = summ[summ['set'] == 'inhadd1000']
    rc = {k: {v: bool(s[(s.key == k) & (s.view == v)]['decided'].any()) for v in VIEWS} for k in HELD_OUT}
    calyx = [f'{k}|{v}' for k, vs in rc.items() for v, ok in vs.items() if ok]
    a9 = agree[agree['set'] == 'inhadd1000'].copy()
    a9['cls'] = [agreement_class(r) for r in a9.to_dict('records')]
    pairs = a9[a9.a.isin(calyx) & a9.b.isin(calyx)]
    agree_pairs = pairs[pairs.cls == 'agree'][['a', 'b']].values.tolist()
    oppose_pairs = pairs[pairs.cls == 'oppose'][['a', 'b']].values.tolist()
    msh = 'megamat/kc_soma/sharing'
    mrows = a9[((a9.a == msh) & a9.b.isin(calyx)) | ((a9.b == msh) & a9.a.isin(calyx))]
    m_agree = [r['b'] if r['a'] == msh else r['a'] for r in mrows.to_dict('records') if r['cls'] == 'agree']
    m_oppose = [r['b'] if r['a'] == msh else r['a'] for r in mrows.to_dict('records') if r['cls'] == 'oppose']
    panels = {panel_of(r) for r in calyx}
    strength_panels = {panel_of(r) for r in calyx if r.endswith('|strength')}
    lad = ladders[ladders.ladder == 'additive_term'].set_index('reading')

    def pushes(r, d):
        return r in lad.index and lad.loc[r, 'cls'] == 'pushes' and lad.loc[r, 'direction'] == d
    pn_up = pushes('megamat/pn_dendrite/strength', 'up') and pushes('megamat/pn_bouton/strength', 'up')
    down = [k for k in ('kc_soma/validation2/on', 'kc_soma/cmix/on', 'kc_soma/apl16/on') if pushes(f'{k}|strength',
                                                                                                    'down')]
    cost = bool(pn_up and len(down) >= 2)
    failed = sorted(set(check.loc[~check['passed'].astype(bool), 'key'])) if len(check) else []
    letters = []
    if len(panels) >= 2 and strength_panels and not oppose_pairs:
        letters.append('a')
    elif oppose_pairs:
        letters.append('b')
    elif len(strength_panels) == 1 and len(panels) == 1:
        letters.append('c')
    elif not strength_panels:
        letters.append('d')
    if cost:
        letters.append('e')
    if m_agree:
        letters.append('f')
    if failed:
        letters.append('i')
    return dict(reads_calyx=rc, calyx_readings=calyx, agree=agree_pairs, oppose=oppose_pairs,
                megamat_sharing_agrees=m_agree, megamat_sharing_opposes=m_oppose,
                ladders={f'{r.ladder}|{r.reading}': dict(cls=r.cls, direction=getattr(r, 'direction', None))
                         for r in ladders.itertuples()},
                cost_is_the_additive_terms=dict(holds=cost, pn_stages_push_up=pn_up, pushed_down=down),
                read_once_failed=failed, read_by_halves=failed, outcomes=letters, outcome_text={k: OUTCOMES[k] for k in letters},
                note="part B gives (g) and (h); a letter of (a) to (d) is the first that applies")


def part_part_a() -> dict:
    """Part A's steps 1 to 4 on the saved views (part_a_*.csv) and the classes (part_a_classes.json)."""
    lock = require_lock()
    t0 = time.time()
    err = errors_table()
    parts = pd.read_parquet(views_dir() / 'parts.parquet')
    cons, summ = step1_consistency(err)
    _write_csv(cons, 'part_a_consistency.csv')
    _write_csv(summ, 'part_a_consistency_summary.csv')
    check = read_once_check2(err, parts)
    _write_csv(check, 'part_a_read_once_check.csv')
    halves = sorted(set(check.loc[~check['passed'].astype(bool), 'key']))
    agree = step2_agreement(err, parts, halves)
    _write_csv(agree, 'part_a_agreement.csv')
    lad = step3_ladders(err, parts, halves)
    _write_csv(lad, 'part_a_ladders.csv')
    fpt = fit_points_table(err)
    _write_csv(fpt, 'part_a_fit_points.csv')
    cl = part_a_classes(summ, agree, lad, check)
    pick = step4_megamat_pick(err, cl['reads_calyx'])
    _write_csv(pick, 'part_a_megamat_pick.csv')
    cl.update(time=_now(), host=_host(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'part_a_classes.json', cl)
    provenance('part_a', lock)
    return cl


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def provenance(part: str, lock: Mapping, **extra) -> None:
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


def part_score() -> dict:
    """The score: part A's classes (part_a_classes.json, `--part part_a`) and, once part B's reads are in, atlas's
    `E150_input_flies.score_part_b(lock)` (its (g) and (h) and tables); classes.json with the outcome letters (part A's
    first letter, then (e) to (i) beside)."""
    lock = require_lock()
    pa = json.loads((results_dir() / 'part_a_classes.json').read_text()) if (results_dir() / 'part_a_classes.json'
                                                                            ).exists() else None
    if pa is None:
        raise RuntimeError('part A is not scored yet (--part part_a)')
    pb, why = None, ''
    if len(reads_table()):
        try:
            from experiments import E150_input_flies as IF
            pb = IF.score_part_b(require_lock('B'))
        except Exception as e:          # part B's score is atlas's; recorded, part A's classes stand
            why = f'{type(e).__name__}: {e}'
    letters = list(pa.get('outcomes') or [])
    if pb:
        letters += [k for k in (pb.get('outcomes') or []) if k in ('g', 'h', 'i') and k not in letters]
    rec = dict(part_a=pa, part_b=pb, part_b_waits=None if pb else (why or 'no part-B read yet'),
               outcomes=letters, outcome_text={k: OUTCOMES[k] for k in letters}, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock)
    return dict(outcomes=letters, part_b=bool(pb), part_b_waits=rec['part_b_waits'])


# variants.csv's columns taken from a read's row in the reads (the run's own record where the row lacks one)
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *PARAM_KEYS, *(f'off_{k}' for k in PARAM_KEYS), 'thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on',
    'target_off', 'frac_on_target', 'frac_off_target', 'at_bound_thr', 'at_bound_apl', 'held', 'rate_on', 'rate_off',
    'max_count_on', 'max_count_off', 'input_sha256', 'input_variant', 'pn_inhadd', 'pn_inhsc', 'hold_n_sims')


def run_kind(step: int, setting: str, inp: str, fly: str, wiring: str) -> str:
    """A run's description for variants.csv."""
    what = {'family': "the family's held point", 'A1': "A1 at E136's classed point",
            'F1000': 'F at pn_inhadd 1000 (E139)', 'K1000': 'K at pn_inhadd 1000 (E139)'}[setting]
    if fly == IDENTITY_FLY:
        return (f"the identity run (step {step}): {what} on the lab's {inp} input (an input fly with no deviation), "
                f'wiring {wiring}, both response rates re-held')
    return (f"{what} read at fixed parameters on {inp}'s ORN input fly {fly} (the lab's input plus the fly's "
            f"reproducible deviation, E85's rule), wiring {wiring}, both response rates re-held (step {step})")


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in results_dir(), for the model-output archive's params.csv: one row per run the archive holds
    (`arch`, default archive_dir(); <tag>_run.json in step<k>/<setting>/<input>/<wiring>/<fly>/, written there by hal's
    runner from every host that ran it). A row has the tag (the files' variant name, unique over the archive), the step,
    setting, its E136 arm, input, fly and wiring, the folder (subdir, relative to `arch`; part, its top folder), a
    description (`run_kind`), the model, the coordinates (z_<name>), and from the reads' row of the tag (`reads_table`) both
    conditions' absolute parameters, the hold, the PN terms, the input's hash and the response rates
    (VARIANT_READ_COLUMNS; the run's own record where the row lacks one), and where and when it ran. A run with no row in
    the reads is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted(arch.glob('step*/*/*/*/*/*_run.json')):
        d = json.loads(q.read_text())
        tag = d['tag']
        setting, inp, fly, wiring = parse_tag(tag)
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        sub = q.parent.relative_to(arch).as_posix()
        step = int(row.get('step', d.get('step')))
        r = dict(tag=tag, variant=tag, step=step, setting=setting, arm=d.get('arm'), input=inp, panel=inp, fly=fly,
                 wiring=wiring, subdir=sub, part=sub.split('/')[0], reading='identity' if fly == IDENTITY_FLY else 'read',
                 kind=run_kind(step, setting, inp, fly, wiring), model=d.get('model'))
        r.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
        for c in VARIANT_READ_COLUMNS:
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                v = (d.get('params') or {}).get(c) if c in PARAM_KEYS else (
                    (d.get('params_off') or {}).get(c[len('off_'):]) if c.startswith('off_') else d.get(c))
            r[c] = v
        r.update(host=row.get('host', d.get('host')), lane=row.get('lane', d.get('lane')),
                 time=row.get('time', d.get('time')))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json under {arch}/step<k>/<setting>/<input>/<wiring>/<fly>/')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])}')
    _write_csv(df, 'variants.csv')
    return df


def part_variants() -> dict:
    """variants.csv for the model-output archive's params.csv (`write_variants`): counts by step, setting and input."""
    df = write_variants()
    return dict(n=int(len(df)), by_step=df.groupby(df['step'].astype(str)).size().to_dict(),
                by_setting=df.groupby('setting').size().to_dict(), by_input=df.groupby('input').size().to_dict())


PARTS: Tuple[str, ...] = ('lock', 'lock_input_flies', 'step0', 'views', 'part_a', 'score', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1, help='--part views: processes')
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(a.jobs) if a.part == 'views' else fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

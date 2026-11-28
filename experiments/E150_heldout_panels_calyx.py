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
- Part B's inputs (PART_B_INPUTS): 'validation2' and 'mixtures' (E136's read panels: a mixtures read holds both the
  control and the kiwi mixtures' stimuli, as E136's reads do). An input fly is atlas's, from E147's module:
  `E147.input_fly(fly, panel, variant)` with atlas's panel names (`input_panel_names(input)`: 'validation2' -> its one
  panel, 'mixtures' -> the control and kiwi mixture panels, combined as atlas's module combines them for one read), and
  `E147.zero_deviation_input(panel)` for the identity. Fly labels `input_fly_labels(input)` ('f0', 'f1', ...; atlas's
  `E147.input_flies(panel)` order) and IDENTITY_FLY ('zero').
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
- Part B's score: atlas's `E150_input_flies.score_part_b(lock) -> dict` (with its tables), called by this module's
  `--part score` beside part A's classes.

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
    """atlas's panel names in E147's module for a part-B input (atlas posts them; 'mixtures' is read as one input that
    holds both mixture panels)."""
    return {'validation2': ('validation2',), 'mixtures': ('control', 'kiwi')}[inp]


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

def lock_contents() -> dict:
    """The lock: part A's definitions (the panels, views, splits, settings, sets, ladders, readings, classes, outcomes,
    the prediction per reading) and part B's points and settings; 'input_flies' None until atlas's section is appended
    (`part_lock_input_flies`)."""
    raise NotImplementedError


def part_lock() -> dict:
    """Writes the lock to results/.../lock.json and LOCK_COPY (commit the copy before any other part)."""
    raise NotImplementedError


def part_lock_input_flies() -> dict:
    """Appends atlas's part-B section (`E150_input_flies.lock_section()`) to the committed lock as 'input_flies', with a
    revision entry, before any part-B read (PermissionError once a part-B row, claim or run exists); writes both copies
    (commit the copy before any part-B read)."""
    raise NotImplementedError


def require_lock(part: str = 'A', copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; part 'B' also requires the 'input_flies' section. PermissionError otherwise."""
    raise NotImplementedError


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

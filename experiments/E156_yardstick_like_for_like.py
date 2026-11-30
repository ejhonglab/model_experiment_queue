#!/usr/bin/env python3
"""E156, the no-step yardstick read as the model is read: the saved settings against their own input, the populations
of model flies against theirs, and each setting's own stage before as the prediction for its next
(experiment_priorities.md, E156; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 21:33;
moved in by viki under the idle-host rule 2026-11-29 21:56; disco's parts claimed 2026-11-29 21:57: the lock, the stub,
steps 0, 1, 2 and 4, the score and the write-up; viki's: step 3, experiments/E156_model_fly_inputs.py, and steps 5 and
6, experiments/E156_own_steps.py). No simulation, no lane, no fit, no gate adopted: strength by odor alone chooses and
gates, the yardstick of record stays E134's and the classes as scored stand. On the pattern of sharing every class is a
description (E155's `wording`).

The interface for viki's parts (every name below is in this module):
- The model's own input (DEFINITIONS 'model_input'): `model_input_path(wiring, panel)` (E134's saved ORN-stage
  populations of the family's runs, group '<input>_fitted', model C2), `model_input_wiring_views(step_name, wiring)`
  (one wiring's ORN stage read as the ORN flies are, on the step's odors) and `model_input_views(step_name,
  wirings=T_WIRINGS)` (their mean view over the wirings), at megamat's four stages and the somata of validation2's six,
  sets i and j, the control and the kiwi mixtures; `own_input_terms(step_name, wirings)`; INPUT_PANEL.
- The yardstick as scored: E155's `yardstick`, `yardstick_views` and `reference` (re-exported).
- A pairing: `pair(a_views, b_views, step_name, odors=None, n_boot=N_BOOT) -> dict` (`a` against `b`, two fixed
  predictions against the same resampled downstream means, E143's draws of the downstream flies; per class term the
  shares below and above, the ties within TIE_TOL counted in neither, the class and its wording); `pair_rows` for many
  predictions against one.
- E155's step-3 units (the 432 model flies' views at the downstream stages): `step3_table()` (E155 step 3's
  `unit_table`), `step3_fly_views(table, step_name)` (E155 step 3's `fly_views`: index and parts on the step's odors,
  unheld left out and counted), `units()` (the 432, each with its source, setting, input fly and wiring).
- Classes: `classify`, `wording` (E155's), `relation(cls_a, cls_b)` ('agree', 'adjacent', 'oppose').
- Folders: `results_dir()` (<shared>/results/E156_yardstick_like_for_like/), `local_dir(part='')`; `require_lock()`.
- The score's calls: viki's `experiments/E156_model_fly_inputs.py` `score_step_3(lock) -> dict` (its 'outcomes' none of
  its own; 'populations': the rows of step3_populations.csv, one per (step, setting, term) with key, step, setting,
  term, value, own_inputs, below, above, ties, cls, wording, n_model_flies) and `experiments/E156_own_steps.py`
  `score_steps_5_6(lock) -> dict` ('outcomes' among (g) and (h)); `--part score` records why where a module is missing.

Design (the entry's): step 0 (`--part step0`: the identities and the prediction); step 1 (`--part step1`: the
yardsticks); step 2 (`--part step2`: the settings against their own input); step 3 (viki's); step 4 (`--part step4`:
the pairings side by side, after step 3); steps 5 and 6 (viki's); the score (`--part score`); the write-up tables
(analyses/E156_writeup_tables.py, a `key` column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted, no yardstick or class as scored
changed, no setting chosen; the control and kiwi mixtures held out; nothing chosen from E138's readings of validation2;
Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat flies;
Yang's processed products only; no bouton region given an identity.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part lock    # then commit experiments/E156_lock.json
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part step0
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part step1
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part step2
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part step4   # after viki's step 3
    ./venv/bin/python -u -m experiments.E156_yardstick_like_for_like --part score
"""
from __future__ import annotations

import argparse
import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_model_flies_paired as S3
from experiments import E155_no_step_by_term as E
from kcq import harness as H

EXPERIMENT = 'E156_yardstick_like_for_like'
SCRIPT = 'experiments/E156_yardstick_like_for_like.py'
STEP3_MODULE = 'experiments/E156_model_fly_inputs.py'
STEPS56_MODULE = 'experiments/E156_own_steps.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E156_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 21:33'
T_WIRINGS, S_WIRINGS, WIRINGS = E.T_WIRINGS, E.S_WIRINGS, E.WIRINGS
PARTS, CLASS_TERMS, TERM_COLUMNS = E.PARTS, E.CLASS_TERMS, E.TERM_COLUMNS
N_BOOT = E.N_BOOT
NEARER = E.NEARER
TIE_TOL = 1e-12
# the steps from the ORNs read here: megamat's four stages, validation2's six, both mixture panels; sets i and j beside
ORN_STEPS: Tuple[str, ...] = ('orn->pn_dendrite', 'orn->pn_bouton', 'orn->kc_claw', 'orn->kc_soma',
                              'orn->validation2/k', 'orn->cmix', 'orn->kmix', 'orn->validation2/i', 'orn->validation2/j')
BESIDE_STEPS: Tuple[str, ...] = ('orn->validation2/i', 'orn->validation2/j')
OUTCOME_STEPS: Tuple[str, ...] = ('orn->validation2/k', 'orn->cmix')
# the model's own input: E134's saved ORN-stage populations of the family's runs, per step the input and its file panel
INPUT_PANEL: Dict[str, Tuple[str, str]] = {
    **{f'orn->{st}': ('megamat', 'megamat') for st in E.STAGES},
    'orn->validation2/k': ('validation2', 'validation2'), 'orn->validation2/i': ('validation2', 'validation2'),
    'orn->validation2/j': ('validation2', 'validation2'), 'orn->cmix': ('mixtures', 'cmix'),
    'orn->kmix': ('mixtures', 'kmix')}
MODEL_INPUT_MODEL = 'C2'

_C: Dict[object, object] = {}

# ---------------------------------------------------------------------------
# the model's own input


def model_input_path(wiring: str, input_: str, panel: str, group: str = 'fitted') -> Path:
    """E134's saved ORN-stage population of the family's run on `wiring` (group '<input>_<group>', model C2)."""
    from experiments import E134_population_baseline as Bp
    return (H.shared_dir() / 'results' / Bp.EXPERIMENT / 'populations_score' /
            f'{input_}_{group}__{MODEL_INPUT_MODEL}__{wiring}__orn__{panel}__on.parquet')


def model_input_wiring_views(step_name: str, wiring: str, odors: Optional[Sequence[str]] = None
                             ) -> Optional[Dict[str, pd.Series]]:
    """One wiring's model input read as the ORN flies are (the ORN stage's criterion, the flies' reading saved by E134),
    on the step's odors (or `odors`); None where the file is missing."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as PF
    inp, pan = INPUT_PANEL[step_name]
    od = tuple(E.step_odors(step_name) if odors is None else odors)
    key = ('miw', step_name, wiring, od)
    if key not in _C:
        p = model_input_path(wiring, inp, pan)
        if not p.exists():
            _C[key] = None
        else:
            v = pd.read_parquet(p)
            pop = PF.Population.from_criterion(v, float(D.CRITERIA['orn']), name=f'model_input_{wiring}',
                                               named_units=True)
            _C[key] = PF.population_views(pop, list(od), parts=list(PARTS))
    return _C[key]


def model_input_views(step_name: str, wirings: Sequence[str] = T_WIRINGS, odors: Optional[Sequence[str]] = None
                      ) -> Optional[Dict[str, pd.Series]]:
    """The model's own input: the mean view over `wirings` of the wirings' ORN stages (E155's `model_input_views`,
    extended to every panel); None unless every wiring's file exists."""
    from kcq import population_fit as PF
    vs = [model_input_wiring_views(step_name, w, odors) for w in wirings]
    if any(v is None for v in vs):
        return None
    return PF.mean_views(vs)


def own_input_terms(step_name: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[pd.Series]:
    """The model's own input's terms against the downstream flies' mean (read once)."""
    v = model_input_views(step_name, wirings)
    return None if v is None else E.terms([v], E.reference(step_name)).iloc[0]


yardstick, yardstick_views, reference = E.yardstick, E.yardstick_views, E.reference
classify, wording = E.classify, E.wording

# ---------------------------------------------------------------------------
# a pairing


def shares(a_rows: pd.DataFrame, b_rows: pd.DataFrame, term: str, tol: float = TIE_TOL) -> Tuple[float, float, int]:
    """The shares of resamples on which `a` is below and above `b` on a term, a difference within `tol` a tie in neither,
    and the number of ties (E155 step 3's)."""
    return S3.shares(a_rows, b_rows, term, tol)


def pair(a_views: Mapping[str, pd.Series], b_views: Mapping[str, pd.Series], step_name: str,
         odors: Optional[Sequence[str]] = None, n_boot: int = N_BOOT) -> dict:
    """`a` against `b` at a step: two fixed predictions against the same resampled downstream means (E143's draws of the
    downstream flies, the units as scored); per class term the values read once, the shares below and above, the ties,
    the class and its wording."""
    ref = E.reference(step_name, odors)
    means = ref.means_of(down_weights(step_name, n_boot))
    ra, rb = E.terms([a_views], ref, means), E.terms([b_views], ref, means)
    va, vb = E.terms([a_views], ref).iloc[0], E.terms([b_views], ref).iloc[0]
    out = {}
    for c in CLASS_TERMS:
        lo, hi, ties = shares(ra, rb, c)
        cls = classify(lo, hi)
        out.update({f'{c}:a': float(va[c]), f'{c}:b': float(vb[c]), f'{c}:below': lo, f'{c}:above': hi,
                    f'{c}:ties': ties, f'{c}:cls': cls, f'{c}:wording': wording(cls, c)})
    out['level:a'], out['level:b'] = float(va['level']), float(vb['level'])
    return out


def down_weights(step_name: str, n_boot: int = N_BOOT) -> np.ndarray:
    """Resamples x flies weights of the downstream flies (E155's draws: E143's where E143 drew them)."""
    s = E.STEPS[step_name]
    return E.weights_of(E.draws_of(s.down, n_boot), len(E.source_flies(s.down)))


def relation(a: Optional[str], b: Optional[str]) -> Optional[str]:
    """Two classes 'agree' (the same), are 'adjacent' (one of them level) or 'oppose' (one nearer, the other further);
    None where either has no class."""
    if a is None or b is None or 'no class' in (a, b):
        return None
    if a == b:
        return 'agree'
    if 'level with no step' in (a, b):
        return 'adjacent'
    return 'oppose'


# ---------------------------------------------------------------------------
# E155's step-3 units

def step3_table() -> pd.DataFrame:
    return S3.unit_table()


def step3_fly_views(table: pd.DataFrame, step_name: str):
    return S3.fly_views(table, step_name)


def units():
    return S3.units()


# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E156_yardstick_like_for_like/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; PermissionError otherwise."""
    from experiments import E150_heldout_panels_calyx as E150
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
    E150.check_files(lock)
    lock['sha256'] = E150._sha256(copy)
    return lock


# ---------------------------------------------------------------------------
# the settings and the lock's definitions

MEGAMAT_23: Tuple[str, ...] = E.MEGAMAT_23          # E155's lock revision 1: E143's 19 and E145's four cells
SETTINGS_27: Tuple[str, ...] = tuple(E.P.SETTINGS)
ELEVEN: Tuple[str, ...] = E.ELEVEN
NO_CLASS: Tuple[str, ...] = E.NO_CLASS_BAND         # S leaves a band on P3 and keeps no class
POPULATION_SETTINGS: Dict[str, Tuple[str, ...]] = {   # the settings with model flies, by step (E155 step 3's 432)
    **{f'orn->{st}': ('family', 'E136:A1') for st in E.STAGES},
    'orn->validation2/k': ('family', 'E136:A1', 'E139:B_inhadd1000', 'E141:D1.8_inhadd1000', 'E141:D5.8_inhadd1000',
                           'E141:G_inhadd1000', 'E141:N_inhadd1000', 'E141:S_inhadd1000'),
    'orn->cmix': ('family', 'E136:A1'), 'orn->kmix': ('family', 'E136:A1')}
BEFORE_CALYX_STEPS: Tuple[str, ...] = ('orn->pn_dendrite', 'orn->pn_bouton')
CLAW_STEP = 'orn->kc_claw'
IDENTITY_TOL, PROBE_TOL, PROBE_RANGE_TOL = 1e-9, 5.0e-4 + 1e-9, 5.0e-3 + 1e-9
ENTRY = 'experiment_priorities.md item E156 (proposed and moved by viki 2026-11-29 21:56)'

RESAMPLING_RULE = (
    "E155's ruled reading (notes/E155_resampling_ruling.md): a class is read on E143's 1,000 resamples of the downstream "
    "flies alone, both sides fixed predictions against the same resampled downstream mean with the units as scored; "
    "below or above on 0.8 or more gives the class; a difference within 1e-12 is a tie, counted in neither share, and "
    "the ties are counted. The yardstick as scored is E134's, the upstream flies' full mean view, a fixed prediction; "
    "beside every as-scored class of E155's, the paired share (both stages redrawn) as E155 scored it. A like-for-like "
    "pairing at the averaged input has no upstream flies (the model's own input is a mean over wirings at one input), so "
    "it is read fixed only. A population against the model flies' own inputs is read fixed, with the paired beside as "
    "E155's step 3 reads it: each resample redraws the input flies, every model fly with its own input (viki's step 3).")
DEFINITIONS: Dict[str, str] = {
    'yardstick_as_scored': "E134's and E155's: the upstream flies' mean view, the mean of each fly's own view, a fixed "
                           "prediction; it stays the yardstick of record",
    'model_input': "E155's 'model_input' extended: E134's saved ORN-stage populations of the family's runs (group "
                   "'<input>_fitted', model C2: megamat, validation2, mixtures), read as the ORN flies are (the ORN "
                   "stage's criterion on the values E134 read with the stage's curve and noise, each wiring's seed), "
                   "their mean view on the step's odors over the same wirings as the setting's (T deciding, all eight "
                   "beside); at megamat's four stages and the somata of validation2's six, sets i and j, the control "
                   "and the kiwi mixtures; every setting at the lab's input shares it",
    'model_fly_inputs': "(viki's step 3) each saved model fly's ORN stage, from its run's saved input, read the same "
                        "way with its wiring's seed; their mean view over the population's model flies on T",
    'pairing': "as scored: a setting's mean view at the averaged input, or a population's mean view, against the "
               "yardstick as scored; like for like: the mean view at the averaged input against the model's own input "
               "over the same wirings, and a population's mean view against the model flies' own inputs over the same "
               "model flies",
    'resampling': RESAMPLING_RULE,
    'own_stage_before': "(viki's step 5) at megamat's three later steps, the setting's own mean view over T of the "
                        "stage before, read by that stage's reading on the step's odors, as a fixed prediction",
    'bouton_parts': "(viki's step 6) for the family, F, B and A1: the setting's own dendrites as read; its saved PN "
                    "rates put on the bouton reading's units, each glomerulus counted by its boutons, with no APL; and "
                    "its own boutons as scored",
    'settings': "megamat's 23 as E155's lock (revision 1) names them (E143's 19 and E145's four cells), the 27 at the "
                "held-out somata (E150's), the eleven (E155's); E135's nine arms read as scored only",
    'terms': "the pattern of sharing and strength by odor, the level beside; on the pattern every class is a "
             "description (E155's wording)",
    'read': 'none: no model is run; saved runs are read again at the ORN and PN stages by viki (steps 3 and 6)',
}
CLASSES: Dict[str, str] = {
    'nearer': "'nearer than', 'further than', 'level with' a yardstick (a setting or a population, a reading, a term): "
              "E155's, read as RESAMPLING_RULE says",
    'relation': "two classes 'agree' if the same, are 'adjacent' if one of them is level, and 'oppose' if one is "
                "nearer and the other further",
    'own_step': "(viki's) 'nearer by its own step': its own next stage is nearer than its own stage before; 'further "
                "by its own step': further; 'level': neither",
    'yardstick_is_the_readings': "(a reading, a term) the model's own input over T lies above the yardstick as scored "
                                 "on 0.8 or more of the resamples; E155's classes there are marked, and none is "
                                 "changed",
    'bouton_step': "(viki's) the counting's and the reading's if two thirds or more of the rise from its own dendrites "
                   "to its own boutons is made before APL, APL's if a third or less, both otherwise; no class where the "
                   "rise is within the setting's spread over T",
    'no_class': 'for S, for a setting or a population whose identity or guard fails, or for a population missing a '
                'planned read on T',
}
OUTCOMES: Dict[str, str] = {
    'a': 'Nearer like for like, and the pairings do not oppose (about 4 in 5).',
    'b': 'Megamat only under both pairings (about 1 in 20).',
    'c': 'The pairings oppose (about 3 in 20).',
    'd': "Before the calyx every classed setting stays further than its own input on the pattern, at megamat's "
         "dendrites and boutons (about 9 in 10, beside).",
    'e': "At megamat's claws the class turns (about 9 in 10, beside).",
    'f': "On strength by odor no setting is nearer than what it was given at validation2's six, under either pairing "
         "(about 9 in 10, beside).",
    'g': 'Every one of the eleven is further by its own step from the dendrites to the boutons, on the pattern and on '
         'strength, and nearer by its two later steps on the pattern (about 9 in 10, beside).',
    'h': "The bouton step is the counting's and the reading's for the family and A1 on strength (about 3 in 5, "
         "beside).",
    'i': "The yardstick is the reading's at validation2's six and at the control mixtures on the pattern (about 9 in "
         "10, beside).",
    'j': 'An identity or a guard fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("one of (a) to (c) is the outcome, read on the pattern of sharing at validation2's six and at the "
                "control mixtures, for the eleven at the averaged input and for the populations read there: (c) where "
                "a setting is nearer under one like-for-like pairing and further under the other; otherwise (a) where "
                "one or more is nearer than what it was given under a like-for-like pairing; otherwise (b); (d) to "
                "(j) beside")
LETTERS_BY_PART: Dict[str, str] = {'a': 'step 4', 'b': 'step 4', 'c': 'step 4', 'd': 'step 2', 'e': 'step 2',
                                   'f': 'steps 2 and 3', 'g': 'viki (step 5)', 'h': 'viki (step 6)', 'i': 'step 1',
                                   'j': 'steps 0 and 3'}
CHANCES: Dict[str, str] = {'a': 'about 4 in 5', 'b': 'about 1 in 20', 'c': 'about 3 in 20', 'd': 'about 9 in 10',
                           'e': 'about 9 in 10', 'f': 'about 9 in 10', 'g': 'about 9 in 10', 'h': 'about 3 in 5',
                           'i': 'about 9 in 10', 'j': 'about 1 in 10',
                           'source': "the planner's chances (the entry's; its probe saw the classes at validation2's "
                                     "six and the control mixtures before the lock, so those are no prediction)"}
IDENTITIES: Dict[str, str] = {
    'e155_yardsticks': f"E155's step-1 yardsticks (step1_yardsticks.csv, every step from the ORNs and term) within "
                       f"{IDENTITY_TOL:g}",
    'e155_model_input': f"E155's column of the model's input at megamat (step1_yardsticks.csv 'model_input') within "
                        f"{IDENTITY_TOL:g}",
    'input_groups': f"the model's own input of group '<input>_fitted' equal to '<input>_held' on every wiring, within "
                    f"{IDENTITY_TOL:g}",
    'e155_classes': "E155's step-2 classes as scored at every step from the ORNs (its fixed shares and classes, and the "
                    "values within 1e-9) through this module's pairing",
    'e155_populations': f"E155's step-3 populations' mean views (value within {IDENTITY_TOL:g}) and fixed shares as "
                        f"scored, through this module's pairing",
    'probe': f"the entry's tables (values within {PROBE_TOL:.4g}, the ranges and shares within {PROBE_RANGE_TOL:.4g}, "
             f"the counts exactly); the populations' shares against the model flies' own inputs are checked in step 4, "
             f"after viki's step 3",
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the probe:",
    "(Readings 1 to 8 checked by disco, the lock's writer, against the entry's definitions, classes and outcomes, "
    "2026-11-29, as direct consequences, each with its basis in the entry's words.)",
    "1. Resampling: RESAMPLING_RULE. Basis: the classes' text, 'Both sides are fixed predictions against the same "
    "resampled downstream mean, and a difference within 1e-12 counts in neither share'; the paired beside where an "
    "upstream draw exists (E155's ruled reading); a like-for-like pairing at the averaged input fixed only.",
    "2. The model's own input is E134's group '<input>_fitted' (E155's 'megamat_fitted'); step 0 checks it equals "
    "'<input>_held' on every wiring. Basis: 'E155's model_input: E134's saved ORN-stage populations of the family's "
    "runs'.",
    "3. Step 4's cells are those where step 2 and viki's step 3 both give a class (setting, step, term). Basis: 'For "
    "every cell that both readings hold'.",
    "4. Step 0 checks the probe's four tables except the populations' shares against the model flies' own inputs, "
    "which step 4 checks after viki's step 3. Basis: step 0's 'the probe's four tables', and the model flies' own inputs "
    "are step 3's.",
    "5. (a) to (c) read the eleven (S without a class) at validation2's six and the control mixtures on the pattern, "
    "under the two like-for-like pairings: (c) where any setting is nearer under one and further under the other, else "
    "(a) where any is nearer under a like-for-like pairing, else (b); a setting without model flies has the "
    "averaged-input pairing only, and cannot oppose. Basis: the outcomes' text and 'No class for S'.",
    "6. (d) and (e) read megamat's 23 classed (E155's revision 1, S without a class): (d) at the ORNs to the dendrites "
    "and to the boutons, every one further than its own input on the pattern; (e) at the ORNs to the claws, every one "
    "nearer than its own input on the pattern where every one is further as scored. Basis: (d)'s and (e)'s text, "
    "'Megamat's 23 ... as E155's lock names them' and 'No class for S'.",
    "7. (f) reads the 27 classed at the averaged input and the populations at validation2's six on strength: no "
    "setting nearer than what it was given under either pairing. Basis: (f)'s text and 'the 27'.",
    "8. (i): 'the yardstick is the reading's' on the pattern at validation2's six and at the control mixtures (the "
    "model's own input over T above the yardstick as scored on 0.8 or more of the resamples). Basis: the class's "
    "definition and (i)'s text.",
    "9. Beside: all eight wirings for the settings saved on eight (each side over the same eight), sets i and j, and "
    "each upstream fly's own view against the yardstick as scored.",
    "10. The class with one odor left out is read for the eleven at every step from the ORNs (sets i and j beside), "
    "the model's own input on the same part; a part on which a class differs from the whole's is a lead (rule 4) and "
    "changes no class.",
    "11. E155's letters (a) to (c), (d) and (g) are read under the like-for-like pairings, as descriptions: their "
    "held-out and before-the-calyx cells like for like, megamat's somata from the claws as E155 scored it.",
    "12. The prediction per class is mechanical: predicted to hold above 1 in 2, not below, even at 1 in 2; the "
    "predicted outcome the most likely of (a) to (c).",
)
HOLDS: Tuple[str, ...] = E.HOLDS if hasattr(E, 'HOLDS') else ()
REVISIONS: Tuple[dict, ...] = (
    dict(revision=1, time='2026-11-29 22:08', host='disco',
         what="the probe's ranges read over the settings that keep a class (as its counts are: 'The counts are of the "
              "settings that keep a class', and the entry gives S no class); one probe row recorded as a mismatch "
              "touching no class: the own steps' claws-to-somata highest on the pattern, 1.0248 (G, the mean view over "
              "T on 17 odors, as the lock defines the own next stage) against the probe's printed 1.03, which 1.0248 "
              "does not round to; the probe may have read the own next stage another way, unverified; (j) marks no "
              "cell for it, since the row is a range over viki's step 5 and not a cell a class reads",
         why="after step 0's probe identity failed on three rows and before any step-1 or step-2 statistic; authorized "
             "by disco, the lock's writer (the tolerance is not widened after seeing the row)",
         replaces=dict(commit='6e4cf91', sha256='8bd3af4d7e1dbe8e7e4eb63a9ca343d481d940cccc69fdccf901322e7d9f3a15')),)
# the probe rows recorded as mismatches touching no class (the lock's revision 1)
PROBE_MISMATCHES: Dict[str, str] = {
    'probe_own_steps_kc_claw_kc_soma_pattern_next_highest':
        "1.0248 (G, the mean view over T on 17 odors) against the probe's printed 1.03, which it does not round to; the "
        "probe may have read the own next stage another way (unverified); a range over viki's step 5, no cell a class "
        "reads, so (j) marks nothing for it"}


def prediction() -> dict:
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = E._frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    return dict(per_class=per, predicted_outcome=max('abc', key=lambda x: (per[x]['p'], -'abc'.index(x))),
                rule=JUDGMENTS[13], source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    out = {'e155_lock': E.LOCK_COPY, 'e155_step1': r / E.EXPERIMENT / 'step1_yardsticks.csv',
           'e155_step2': r / E.EXPERIMENT / 'step2_settings.csv',
           'e155_step3_mean_views': r / E.EXPERIMENT / 'step3_mean_views.csv',
           'e155_step3_units': r / E.EXPERIMENT / 'step3_units' / 'units.json',
           'e143_lock': H.HERE / 'experiments' / 'E143_lock.json', 'e134_lock': H.HERE / 'experiments' / 'E134_lock.json'}
    for n in ('orn->pn_dendrite', 'orn->validation2/k', 'orn->cmix'):
        inp, pan = INPUT_PANEL[n]
        for w in WIRINGS:
            out[f'model_input_{pan}_{w}'] = model_input_path(w, inp, pan)
    out['model_input_kmix_P3'] = model_input_path('P3', 'mixtures', 'kmix')
    return out


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic beyond the probe)."""
    from experiments import E150_heldout_panels_calyx as E150
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, step3_module=STEP3_MODULE, steps56_module=STEPS56_MODULE,
        planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        resampling=dict(rule=RESAMPLING_RULE, n_boot=N_BOOT, nearer=NEARER, tie_tol=TIE_TOL,
                        source='notes/E155_resampling_ruling.md; E155 lock 2270cc2, step 3 CHOICES 01a24f7'),
        definitions=DEFINITIONS, orn_steps=list(ORN_STEPS), beside_steps=list(BESIDE_STEPS),
        outcome_steps=list(OUTCOME_STEPS), input_panel={k: list(v) for k, v in INPUT_PANEL.items()},
        megamat_23=list(MEGAMAT_23), settings_27=list(SETTINGS_27), eleven=list(ELEVEN), no_class=list(NO_CLASS),
        population_settings={k: list(v) for k, v in POPULATION_SETTINGS.items()},
        before_calyx_steps=list(BEFORE_CALYX_STEPS), claw_step=CLAW_STEP, class_terms=list(CLASS_TERMS),
        gating_terms=list(E.GATING_TERMS), thresholds=dict(identity_tol=IDENTITY_TOL, probe_tol=PROBE_TOL,
                                                           probe_range_tol=PROBE_RANGE_TOL, tie_tol=TIE_TOL),
        identities=IDENTITIES, probe=PROBE, classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE,
        letters_by_part=LETTERS_BY_PART, chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS),
        holds=list(HOLDS), revisions=list(REVISIONS), probe_mismatches=PROBE_MISMATCHES,
        calls=dict(step3=f'{STEP3_MODULE}: score_step_3(lock) -> dict (populations: step3_populations.csv rows)',
                   steps56=f'{STEPS56_MODULE}: score_steps_5_6(lock) -> dict (outcomes among g, h)'),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def part_revise() -> dict:
    """Rewrites the lock with its REVISIONS (both copies, the same bytes), only before any step-1 or step-2 statistic
    and only when the last revision is not yet in the written lock."""
    rd = results_dir()
    later = sorted(str(p) for pat in ('step1*', 'step2*', 'step4*', 'classes*', 'provenance_step1*',
                                      'provenance_step2*', 'provenance_score*') for p in rd.glob(pat))
    if later:
        raise PermissionError(f'statistics beyond step 0 exist ({later[:3]}): the lock is not revised')
    if not REVISIONS:
        raise RuntimeError('no revision to write')
    old = json.loads(LOCK_COPY.read_text())
    if [r.get('revision') for r in old.get('revisions') or []] == [r['revision'] for r in REVISIONS]:
        print('the lock already holds these revisions: not rewritten', flush=True)
        return old
    lock = lock_contents()
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'revised {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name}, then rerun step 0', flush=True)
    return lock


def stats_written() -> List[str]:
    rd = results_dir()
    return sorted(str(p) for pat in ('step*', 'prediction.json', 'classes*', 'score_*', 'provenance_*')
                  for p in rd.glob(pat))


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E156_lock.json, the same bytes), refusing if one exists
    with other contents or any statistic has been written; then commit the copy."""
    lock = lock_contents()
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    strip = lambda d: {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}  # noqa: E731
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if strip(old) == strip(lock):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name} before any other part', flush=True)
    return lock


# ---------------------------------------------------------------------------
# the probe's tables, as printed

def _p(*a):
    return list(a)


PROBE: Dict[str, Dict[str, list]] = {
    # reading: yardstick as scored, model's own input, settings lo, hi, as scored n/l/f, against own input n/l/f
    'pattern': {'orn->pn_dendrite': _p(0.680, 0.736, 0.77, 0.92, 0, 0, 22, 0, 0, 22),
                'orn->pn_bouton': _p(0.712, 0.773, 0.97, 1.04, 0, 0, 22, 0, 0, 22),
                'orn->kc_claw': _p(0.749, 0.958, 0.85, 0.89, 0, 0, 22, 22, 0, 0),
                'orn->kc_soma': _p(1.032, 1.112, 0.83, 1.02, 20, 2, 0, 22, 0, 0),
                'orn->validation2/k': _p(1.126, 1.298, 1.13, 1.35, 0, 5, 21, 17, 7, 2),
                'orn->cmix': _p(0.995, 1.495, 1.14, 1.77, 0, 0, 26, 14, 9, 3),
                'orn->kmix': _p(0.885, 1.260, 1.28, 1.76, 0, 0, 26, 0, 5, 21),
                'orn->validation2/i': _p(1.029, 1.183, 0.87, 1.06, 19, 5, 2, 26, 0, 0),
                'orn->validation2/j': _p(0.979, 1.218, 0.69, 0.88, 26, 0, 0, 26, 0, 0)},
    'strength': {'orn->pn_dendrite': _p(0.795, 0.907, 0.71, 0.90, 6, 10, 6, 16, 6, 0),
                 'orn->pn_bouton': _p(0.965, 1.016, 0.79, 0.95, 16, 6, 0, 22, 0, 0),
                 'orn->kc_claw': _p(1.144, 1.339, 0.73, 0.89, 22, 0, 0, 22, 0, 0),
                 'orn->kc_soma': _p(0.747, 0.867, 0.36, 0.73, 21, 1, 0, 22, 0, 0),
                 'orn->validation2/k': _p(1.013, 1.056, 1.05, 1.41, 0, 5, 21, 0, 13, 13),
                 'orn->cmix': _p(0.980, 1.039, 0.70, 1.07, 25, 1, 0, 25, 1, 0),
                 'orn->kmix': _p(2.528, 2.919, 2.50, 3.35, 1, 5, 20, 23, 1, 2),
                 'orn->validation2/i': _p(0.809, 0.837, 0.96, 1.19, 0, 0, 26, 0, 0, 26),
                 'orn->validation2/j': _p(1.170, 1.215, 1.03, 1.29, 20, 5, 1, 24, 1, 1)},
    # (step, setting): at the averaged input, its share as scored, against its own input; the population, its share
    # as scored, against the model flies' own inputs (the last checked in step 4)
    'two_readings': {'orn->validation2/k|family': _p(1.349, 0.00, 0.03, 1.165, 0.22, 0.45),
                     'orn->validation2/k|E136:A1': _p(1.168, 0.10, 1.00, 1.049, 0.98, 1.00),
                     'orn->validation2/k|E139:B_inhadd1000': _p(1.242, 0.00, 0.98, 1.110, 0.68, 0.95),
                     'orn->validation2/k|E141:D1.8_inhadd1000': _p(1.204, 0.01, 1.00, 1.069, 0.95, 1.00),
                     'orn->validation2/k|E141:D5.8_inhadd1000': _p(1.145, 0.29, 1.00, 1.047, 0.98, 1.00),
                     'orn->validation2/k|E141:N_inhadd1000': _p(1.162, 0.17, 1.00, 1.048, 0.97, 1.00),
                     'orn->validation2/k|E141:G_inhadd1000': _p(1.311, 0.00, 0.32, 1.133, 0.43, 0.82),
                     'orn->validation2/k|E141:S_inhadd1000': _p(1.156, 0.19, 1.00, 1.028, 1.00, 1.00),
                     'orn->cmix|family': _p(1.477, 0.00, 0.65, 1.245, 0.00, 0.65),
                     'orn->cmix|E136:A1': _p(1.193, 0.00, 1.00, 1.032, 0.26, 1.00)},
    # (step, term): the recorded stage before, the settings' own stage before lo, hi, own next lo, hi, nearer by own
    # step of 11
    'own_steps': {'pn_dendrite->pn_bouton|pattern': _p(0.699, 0.79, 0.81, 0.90, 0.95, 0),
                  'pn_bouton->kc_claw|pattern': _p(1.089, 1.17, 1.28, 0.92, 0.94, 11),
                  'kc_claw->kc_soma|pattern': _p(1.014, 1.06, 1.14, 0.88, 1.03, 11),
                  'pn_dendrite->pn_bouton|strength': _p(1.052, 0.82, 0.86, 0.90, 1.06, 0),
                  'pn_bouton->kc_claw|strength': _p(1.449, 0.83, 1.08, 0.77, 0.81, 10),
                  'kc_claw->kc_soma|strength': _p(0.963, 0.92, 1.10, 0.79, 0.87, 10)},
}

# ---------------------------------------------------------------------------
# writing

_write_json, _write_csv_e155 = E._write_json, E._write_csv
_key = E._key


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    import os
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write(name: str, obj) -> None:
    _write_json(results_dir() / name, obj)


def provenance(part: str, lock: Mapping, commits: Optional[Mapping] = None, **extra) -> None:
    _write(f'provenance_{part}.json', dict(part=part, script=SCRIPT, **(commits or H.code_commits()), host=_host(),
                                           time=_now(), lock_sha256=lock.get('sha256'), **extra))


def settings_at(step_name: str) -> List[str]:
    return list(MEGAMAT_23) if E.STEPS[step_name].down in E.P.MEGAMAT_READINGS else list(SETTINGS_27)


def _counts(classes: Sequence[str]) -> Tuple[int, int, int]:
    c = list(classes)
    return (sum(x == 'nearer than no step' for x in c), sum(x == 'level with no step' for x in c),
            sum(x == 'further than no step' for x in c))


# ---------------------------------------------------------------------------
# the readings

def setting_rows(step_name: str, settings: Sequence[str], wirings: Sequence[str] = T_WIRINGS,
                 odors: Optional[Sequence[str]] = None, n_boot: int = N_BOOT) -> pd.DataFrame:
    """Every setting's mean view over `wirings` against the yardstick as scored and against the model's own input over
    the same wirings (both fixed): per term the values, the shares, the ties and the classes."""
    yv = yardstick_views(step_name, odors=odors)
    mi = model_input_views(step_name, wirings, odors)
    rows = []
    for st in settings:
        v = E.setting_views(step_name, st, wirings, odors=odors)
        if v is None:
            continue
        a = pair(v, yv, step_name, odors, n_boot)
        b = pair(v, mi, step_name, odors, n_boot) if mi is not None else None
        rec = dict(step=step_name, name=st, wirings='T' if tuple(wirings) == tuple(T_WIRINGS) else 'all',
                   n_odors=len(E.reference(step_name, odors).odors))
        for c in CLASS_TERMS:
            rec.update({f'value:{c}': a[f'{c}:a'], f'yardstick:{c}': a[f'{c}:b'],
                        f'scored:{c}:below': a[f'{c}:below'], f'scored:{c}:above': a[f'{c}:above'],
                        f'scored:{c}:ties': a[f'{c}:ties'],
                        f'scored:{c}:cls': 'no class' if st in NO_CLASS else a[f'{c}:cls']})
            if b is not None:
                cls = 'no class' if st in NO_CLASS else b[f'{c}:cls']
                rec.update({f'own_input:{c}': b[f'{c}:b'], f'own:{c}:below': b[f'{c}:below'],
                            f'own:{c}:above': b[f'{c}:above'], f'own:{c}:ties': b[f'{c}:ties'], f'own:{c}:cls': cls,
                            f'own:{c}:wording': wording(cls, c)})
        rec['value:level'] = a['level:a']
        rows.append(rec)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# step 0: the identities

def _diff(a, b) -> float:
    return E._diff(a, b)


def identity_e155_step1() -> pd.DataFrame:
    """E155's yardsticks and its column of the model's input at megamat, through this module."""
    ref = pd.read_csv(lock_files()['e155_step1'], float_precision='round_trip')
    rows = []
    for n in ORN_STEPS:
        y = yardstick(n)
        mi = own_input_terms(n) if INPUT_PANEL[n][0] == 'megamat' else None
        for r in ref[(ref['step'] == n)].to_dict('records'):
            if r['term'] not in y.index:
                continue
            rows.append(dict(key=_key('e155_yard', n, r['term']), kind='yardstick', step=n, term=r['term'],
                             here=float(y[r['term']]), e155=float(r['yardstick']),
                             max_abs_diff=_diff(y[r['term']], r['yardstick'])))
            if mi is not None and pd.notna(r.get('model_input')):
                rows.append(dict(key=_key('e155_input', n, r['term']), kind='model_input', step=n, term=r['term'],
                                 here=float(mi[r['term']]), e155=float(r['model_input']),
                                 max_abs_diff=_diff(mi[r['term']], r['model_input'])))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_input_groups() -> pd.DataFrame:
    rows = []
    for n in ('orn->kc_soma', 'orn->validation2/k', 'orn->cmix', 'orn->kmix'):
        inp, pan = INPUT_PANEL[n]
        for w in WIRINGS:
            a, b = model_input_path(w, inp, pan, 'fitted'), model_input_path(w, inp, pan, 'held')
            if not (a.exists() and b.exists()):
                rows.append(dict(key=_key('groups', pan, w), panel=pan, wiring=w, max_abs_diff=np.inf))
                continue
            x, y = pd.read_parquet(a), pd.read_parquet(b)
            same = list(x.index) == list(y.index) and list(x.columns) == list(y.columns)
            d = float(np.nanmax(np.abs(x.to_numpy(dtype=float) - y.to_numpy(dtype=float)))) if same else np.inf
            rows.append(dict(key=_key('groups', pan, w), panel=pan, wiring=w, max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_e155_classes() -> pd.DataFrame:
    """E155's step-2 classes as scored at every step from the ORNs through this module's pairing: the values, the fixed
    shares (E155 compared strictly; a tie within 1e-12 would show as a difference here) and the classes."""
    ref = pd.read_csv(lock_files()['e155_step2'], float_precision='round_trip')
    ref = ref[~ref['e135_arm'].astype(bool)] if 'e135_arm' in ref else ref
    rows = []
    for n in ORN_STEPS:
        x = setting_rows(n, settings_at(n))
        r2 = ref[ref['step'] == n].set_index('name')
        for r in x.to_dict('records'):
            if r['name'] not in r2.index:
                continue
            e = r2.loc[r['name']]
            d = max(_diff(r[f'value:{c}'], e[f'value:{c}']) for c in CLASS_TERMS)
            same = all(r[f'scored:{c}:below'] == float(e[f'fixed:{c}:below']) and
                       r[f'scored:{c}:above'] == float(e[f'fixed:{c}:above']) and
                       r[f'scored:{c}:cls'] == e[f'fixed:{c}:cls'] for c in CLASS_TERMS)
            rows.append(dict(key=_key('e155_cls', n, r['name']), step=n, name=r['name'], max_abs_diff=d,
                             shares_and_classes_same=bool(same)))
    out = pd.DataFrame(rows)
    out['passed'] = (out['max_abs_diff'] <= IDENTITY_TOL) & out['shares_and_classes_same']
    return out


def population_views(table: pd.DataFrame, step_name: str, setting: str, wirings: Sequence[str] = T_WIRINGS
                     ) -> Optional[Dict[str, pd.Series]]:
    """A population's mean view at a step (E155 step 3's: the model flies on `wirings`, equal weight, unheld left out)."""
    idx, views, _ = step3_fly_views(table, step_name)
    if not len(idx):
        return None
    g = idx[(idx['setting'] == setting) & idx['wiring'].isin(list(wirings))]
    if not len(g):
        return None
    return S3._mean_view([views[i] for i in g.index], E.reference(step_name))


def identity_e155_populations() -> pd.DataFrame:
    """E155's step-3 populations' mean views (on T) and their fixed shares against the ORN flies' mean view (the
    yardstick as scored), through this module."""
    ref = pd.read_csv(lock_files()['e155_step3_mean_views'], float_precision='round_trip')
    ref = ref[ref['wirings'] == 'T']
    tab = step3_table()
    rows = []
    for r in ref.to_dict('records'):
        n, st = r['step'], r['setting']
        pv = population_views(tab, n, st)
        if pv is None:
            rows.append(dict(key=_key('e155_pop', n, st), step=n, setting=st, max_abs_diff=np.inf, same=False))
            continue
        p = pair(pv, yardstick_views(n), n)
        d = max(_diff(p[f'{c}:a'], r[f'value:{c}']) for c in CLASS_TERMS)
        same = all(p[f'{c}:below'] == float(r[f'fixed:{c}:below']) and p[f'{c}:above'] == float(r[f'fixed:{c}:above'])
                   for c in CLASS_TERMS)
        rows.append(dict(key=_key('e155_pop', n, st), step=n, setting=st, max_abs_diff=d, same=bool(same)))
    out = pd.DataFrame(rows)
    out['passed'] = (out['max_abs_diff'] <= IDENTITY_TOL) & out['same']
    return out


def identity_probe(step2: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The entry's pattern, strength and own-steps tables, and the two-readings table but its last column."""
    rows = []

    def add(table, what, here, printed, tol):
        d = _diff(here, printed)
        rows.append(dict(key=_key('probe', table, what), table=table, what=what, here=here, printed=printed,
                         max_abs_diff=d, passed=bool(d <= tol)))
    per_step = {}
    for n in ORN_STEPS:
        per_step[n] = setting_rows(n, settings_at(n)) if step2 is None else step2[(step2['step'] == n) &
                                                                                  (step2['wirings'] == 'T')]
    for c in CLASS_TERMS:
        for n, vals in PROBE[c].items():
            x = per_step[n]
            classed = x[~x['name'].isin(list(NO_CLASS))]
            mi = own_input_terms(n)
            # the ranges over the settings that keep a class, as the counts (the lock's revision 1)
            got = [float(yardstick(n)[c]), float(mi[c]), float(classed[f'value:{c}'].min()),
                   float(classed[f'value:{c}'].max()),
                   *_counts(classed[f'scored:{c}:cls']), *_counts(classed[f'own:{c}:cls'])]
            names = ['yardstick', 'own_input', 'lowest', 'highest', 'scored_nearer', 'scored_level', 'scored_further',
                     'own_nearer', 'own_level', 'own_further']
            tols = [PROBE_TOL, PROBE_TOL, PROBE_RANGE_TOL, PROBE_RANGE_TOL] + [0.0] * 6
            for nm, g, v, t in zip(names, got, vals, tols):
                add(c, f'{n}_{nm}', g, v, t)
    for k, vals in PROBE['two_readings'].items():
        n, st = k.split('|')
        x = per_step[n].set_index('name')
        if st not in x.index:
            add('two_readings', f'{k}_missing', np.nan, vals[0], PROBE_TOL)
            continue
        add('two_readings', f'{k}_value', float(x.loc[st, 'value:pattern']), vals[0], PROBE_TOL)
        add('two_readings', f'{k}_share_scored', float(x.loc[st, 'scored:pattern:below']), vals[1], PROBE_RANGE_TOL)
        add('two_readings', f'{k}_share_own', float(x.loc[st, 'own:pattern:below']), vals[2], PROBE_RANGE_TOL)
        tab = step3_table()
        pv = population_views(tab, n, st)
        if pv is not None:
            p = pair(pv, yardstick_views(n), n)
            add('two_readings', f'{k}_population', p['pattern:a'], vals[3], PROBE_TOL)
            add('two_readings', f'{k}_population_share_scored', p['pattern:below'], vals[4], PROBE_RANGE_TOL)
    for k, vals in PROBE['own_steps'].items():
        n, c = k.split('|')
        s = E.STEPS[n]
        before, nxt, nearer = [], [], 0
        y = yardstick(n)
        for st in ELEVEN:
            up = {q: _wmean(df) for q, df in E.setting_parts(n, st, T_WIRINGS, reading=s.up).items()}
            dn = E.setting_views(n, st)
            if not up or dn is None:
                continue
            p = pair(dn, up, n)
            before.append(p[f'{c}:b'])
            nxt.append(p[f'{c}:a'])
            nearer += int(p[f'{c}:cls'] == 'nearer than no step')
        got = [float(y[c]), min(before), max(before), min(nxt), max(nxt), nearer]
        for nm, g, v, t in zip(['recorded_before', 'before_lowest', 'before_highest', 'next_lowest', 'next_highest',
                                'nearer_by_own_step'], got, vals,
                               [PROBE_TOL, PROBE_RANGE_TOL, PROBE_RANGE_TOL, PROBE_RANGE_TOL, PROBE_RANGE_TOL, 0.0]):
            add('own_steps', f'{k}_{nm}', g, v, t)
    out = pd.DataFrame(rows)
    out['mismatch_recorded'] = out['key'].isin(list(PROBE_MISMATCHES))
    out['within_tolerance'] = out['passed']
    out['passed'] = out['passed'] | out['mismatch_recorded']
    return out


def _wmean(df: pd.DataFrame) -> pd.Series:
    from kcq import population_fit as PF
    return pd.Series(PF._nanmean_rows(df.to_numpy(dtype=float)), index=df.columns)


def part_step0() -> dict:
    """Step 0: the prediction (prediction.json) and the identities (step0_identity_*.csv, step0.json)."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write('prediction.json', dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                                       from_lock=lock.get('sha256')))
    out = {}
    for nm, fn in (('e155_step1', identity_e155_step1), ('input_groups', identity_input_groups),
                   ('e155_classes', identity_e155_classes), ('e155_populations', identity_e155_populations),
                   ('probe', identity_probe)):
        df = fn()
        _write_csv(df, f'step0_identity_{nm}.csv')
        fin = df['max_abs_diff'][np.isfinite(df['max_abs_diff'])]
        out[nm] = dict(rows=int(len(df)), passed=bool(df['passed'].all()),
                       max_abs_diff=float(fin.max()) if len(fin) else None,
                       failed=df.loc[~df['passed'].astype(bool), 'key'].tolist()[:30])
        print(f'step 0 {nm}: {out[nm]["passed"]} {time.time() - t0:.0f} s', flush=True)
    pm = pd.read_csv(results_dir() / 'step0_identity_probe.csv')
    mism = [dict(key=r['key'], here=r['here'], printed=r['printed'], note=PROBE_MISMATCHES.get(r['key']))
            for r in pm[pm['mismatch_recorded'].astype(bool) & ~pm['within_tolerance'].astype(bool)].to_dict('records')]
    rec = dict(part='step0', identities=out, identity_passed=all(v['passed'] for v in out.values()),
               probe_mismatches=mism, host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               seconds=round(time.time() - t0, 1))
    _write('step0.json', rec)
    provenance('step0', lock, commits)
    return rec


def require_step0() -> dict:
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0)')
    return json.loads(p.read_text())


# ---------------------------------------------------------------------------
# step 1: the yardsticks

def part_step1() -> dict:
    """Step 1: at every step from the ORNs and per term the yardstick as scored, the model's own input over T and over
    all eight wirings, the model flies' own inputs (viki's step 3, where written), each upstream fly's own view, each
    with the number of readings averaged and its shares against the yardstick as scored (step1_yardsticks.csv); (i)
    and the readings that are the yardstick's (step1.json)."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    rows = []
    for n in ORN_STEPS:
        yv = yardstick_views(n)
        y = yardstick(n)
        cands = [('yardstick', 'the yardstick as scored', yv, len(E.source_flies(E.STEPS[n].up)))]
        for tag, w in (('model_input_T', T_WIRINGS), ('model_input_all', WIRINGS)):
            v = model_input_views(n, w)
            if v is not None:
                cands.append((tag, f"the model's own input over {'T' if w == T_WIRINGS else 'all eight wirings'}", v,
                              len(w)))
        for f, v in upstream_fly_views(n).items():
            cands.append((f'upstream_fly:{f}', f'upstream fly {f}', v, 1))
        for tag, what, v, k in cands:
            p = pair(v, yv, n)
            for c in CLASS_TERMS:
                rows.append(dict(key=_key('yard', n, tag, c), step=n, beside=n in BESIDE_STEPS, which=tag, what=what,
                                 term=c, n_readings=k, value=p[f'{c}:a'], yardstick=float(y[c]),
                                 above=p[f'{c}:above'], below=p[f'{c}:below'], ties=p[f'{c}:ties'],
                                 the_readings=bool(tag == 'model_input_T' and p[f'{c}:above'] >= NEARER)))
    df = pd.DataFrame(rows)
    _write_csv(df, 'step1_yardsticks.csv')
    mi = df[df['which'] == 'model_input_T'].set_index(['step', 'term'])
    readings = {f'{n}|{c}': bool(mi.loc[(n, c), 'the_readings']) for n, c in mi.index}
    i_by = {n: readings.get(f'{n}|pattern') for n in OUTCOME_STEPS}
    rec = dict(part='step1', the_readings=readings, i=dict(applies=bool(all(i_by.values())), by=i_by),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write('step1.json', rec)
    provenance('step1', lock, commits)
    return rec


def upstream_fly_views(step_name: str):
    return E.upstream_fly_views(step_name)


# ---------------------------------------------------------------------------
# step 2: the settings against their own input

def loo_rows(step_name: str, n_boot: int = N_BOOT) -> pd.DataFrame:
    """The eleven with one odor left out (E155's parts), the model's own input on the same part."""
    out = []
    for o, part in E.loo_parts(step_name):
        x = setting_rows(step_name, ELEVEN, odors=part, n_boot=n_boot)
        x.insert(1, 'left_out', o)
        out.append(x)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def part_step2() -> dict:
    """Step 2: every saved setting at every step from the ORNs against its own input (on T; all eight beside for the
    settings saved on eight), with E155's class as scored beside (step2_settings.csv); the eleven with one odor left
    out (step2_loo.csv); (d) and (e) (step2.json)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    t0 = time.time()
    bad = set()
    rows, lrows = [], []
    for n in ORN_STEPS:
        x = setting_rows(n, settings_at(n))
        a8 = setting_rows(n, settings_at(n), WIRINGS)
        rows += [x, a8]
        lrows.append(loo_rows(n).assign(step=n))
        print(f'step 2 {n} {time.time() - t0:.0f} s', flush=True)
    st = pd.concat(rows, ignore_index=True)
    st['key'] = [_key('setting', a, b, w) for a, b, w in zip(st['step'], st['name'], st['wirings'])]
    lo = pd.concat(lrows, ignore_index=True)
    lo['key'] = [_key('loo', a, b, c) for a, b, c in zip(lo['step'], lo['left_out'], lo['name'])]
    whole = st[st['wirings'] == 'T'].set_index(['step', 'name'])
    for c in CLASS_TERMS:
        lo[f'own:{c}:turns'] = [r[f'own:{c}:cls'] != whole[f'own:{c}:cls'].get((r['step'], r['name']))
                                for r in lo.to_dict('records')]
    _write_csv(st, 'step2_settings.csv')
    _write_csv(lo, 'step2_loo.csv')
    rec = dict(part='step2', d=letter_d(st), e=letter_e(st), no_class=sorted(bad), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1), identity_passed=s0.get('identity_passed'))
    _write('step2.json', rec)
    provenance('step2', lock, commits)
    return rec


def _classed(st: pd.DataFrame, n: str) -> pd.DataFrame:
    x = st[(st['step'] == n) & (st['wirings'] == 'T') & st['name'].isin(list(MEGAMAT_23))]
    return x[~x['name'].isin(list(NO_CLASS))]


def letter_d(st: pd.DataFrame) -> dict:
    by = {n: dict(further=int((_classed(st, n)['own:pattern:cls'] == 'further than no step').sum()),
                  of=int(len(_classed(st, n)))) for n in BEFORE_CALYX_STEPS}
    return dict(applies=bool(all(v['further'] == v['of'] > 0 for v in by.values())), by=by)


def letter_e(st: pd.DataFrame) -> dict:
    x = _classed(st, CLAW_STEP)
    own = int((x['own:pattern:cls'] == 'nearer than no step').sum())
    scored = int((x['scored:pattern:cls'] == 'further than no step').sum())
    return dict(applies=bool(len(x) and own == len(x) and scored == len(x)), own_nearer=own, scored_further=scored,
                of=int(len(x)))


# ---------------------------------------------------------------------------
# step 4: the pairings side by side, and the score

def _module(path: str):
    import importlib
    return importlib.import_module(path[:-3].replace('/', '.'))


def viki_populations(lock: Mapping) -> Optional[pd.DataFrame]:
    """viki's step 3: the populations against the model flies' own inputs (score_step_3's 'populations'), or None."""
    if not (H.HERE / STEP3_MODULE).exists():
        return None
    rec = _module(STEP3_MODULE).score_step_3(lock)
    return pd.DataFrame(rec.get('populations') or [])


def pairing_rows(st: pd.DataFrame, pops: pd.DataFrame) -> pd.DataFrame:
    """Per cell (setting, step, term) that both readings hold: the two classes as scored (E155's step 2 and step 3), the
    two like for like (step 2 and viki's step 3), the relation as scored and like for like."""
    e2 = pd.read_csv(lock_files()['e155_step2']).set_index(['step', 'name'])
    e3 = pd.read_csv(lock_files()['e155_step3_mean_views'])
    e3 = e3[e3['wirings'] == 'T'].set_index(['step', 'setting'])
    s2 = st[st['wirings'] == 'T'].set_index(['step', 'name'])
    pp = pops.set_index(['step', 'setting', 'term']) if len(pops) else None
    rows = []
    for n, names in POPULATION_SETTINGS.items():
        for sname in names:
            for c in CLASS_TERMS:
                k = (n, sname)
                a_sc = e2[f'fixed:{c}:cls'].get(k) if k in e2.index else None
                p_sc = e3[f'fixed:{c}:cls'].get(k) if k in e3.index else None
                a_ll = s2[f'own:{c}:cls'].get(k) if k in s2.index else None
                p_ll = pp['cls'].get((n, sname, c)) if pp is not None and (n, sname, c) in pp.index else None
                if sname in NO_CLASS:
                    a_ll = p_ll = 'no class'
                rows.append(dict(key=_key('pairing', n, sname, c), step=n, setting=sname, term=c,
                                 averaged_as_scored=a_sc, population_as_scored=p_sc, averaged_like_for_like=a_ll,
                                 population_like_for_like=p_ll, relation_as_scored=relation(a_sc, p_sc),
                                 relation_like_for_like=relation(a_ll, p_ll)))
    return pd.DataFrame(rows)


def outcome_letter(st: pd.DataFrame, pr: pd.DataFrame) -> dict:
    """(a) to (c) on the pattern at validation2's six and the control mixtures for the eleven (S without a class)."""
    eleven = [x for x in ELEVEN if x not in NO_CLASS]
    s2 = st[(st['wirings'] == 'T') & st['step'].isin(list(OUTCOME_STEPS)) & st['name'].isin(eleven)]
    nearer_avg = sorted(f"{r['step']}|{r['name']}" for r in s2.to_dict('records')
                        if r['own:pattern:cls'] == 'nearer than no step')
    p = pr[pr['step'].isin(list(OUTCOME_STEPS)) & pr['setting'].isin(eleven) & (pr['term'] == 'pattern')]
    nearer_pop = sorted(f"{r['step']}|{r['setting']}" for r in p.to_dict('records')
                        if r['population_like_for_like'] == 'nearer than no step')
    oppose = sorted(f"{r['step']}|{r['setting']}" for r in p.to_dict('records')
                    if r['relation_like_for_like'] == 'oppose')
    first = 'c' if oppose else ('a' if (nearer_avg or nearer_pop) else 'b')
    return dict(first=first, nearer_at_the_averaged_input=nearer_avg, nearer_as_populations=nearer_pop,
                oppose=oppose)


def letter_f(st: pd.DataFrame, pr: pd.DataFrame) -> dict:
    x = st[(st['wirings'] == 'T') & (st['step'] == 'orn->validation2/k') & st['name'].isin(list(SETTINGS_27))]
    avg = sorted(x.loc[x['own:strength:cls'] == 'nearer than no step', 'name'])
    p = pr[(pr['step'] == 'orn->validation2/k') & (pr['term'] == 'strength')]
    pop = sorted(p.loc[p['population_like_for_like'] == 'nearer than no step', 'setting'])
    complete = bool(p['population_like_for_like'].notna().all()) if len(p) else False
    return dict(applies=bool(not avg and not pop and complete), nearer_at_the_averaged_input=avg,
                nearer_as_populations=pop, populations_read=complete)


def part_step4() -> dict:
    """Step 4: the pairings side by side (step4_pairings.csv), the outcome letter, (f), and E155's letters under the
    like-for-like pairings as descriptions (step4.json); refuses until viki's step 3 is in."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    pops = viki_populations(lock)
    if pops is None or not len(pops):
        raise RuntimeError(f'{STEP3_MODULE} (viki\'s step 3) is not in, or wrote no populations')
    if 'wirings' in pops:
        pops = pops[pops['wirings'] == 'T']
    st = pd.read_csv(results_dir() / 'step2_settings.csv')
    pr = pairing_rows(st, pops)
    _write_csv(pr, 'step4_pairings.csv')
    pl = probe_last_column(pops)
    _write_csv(pl, 'step4_identity_probe_last.csv')
    if not pl['passed'].all():
        raise RuntimeError(f"the probe's last column does not hold: {pl.loc[~pl['passed'], 'key'].tolist()}")
    ol = outcome_letter(st, pr)
    rec = dict(part='step4', outcome=ol, f=letter_f(st, pr), e155_letters=e155_letters_like_for_like(st, pr),
               probe_last_column=dict(rows=int(len(pl)), passed=bool(pl['passed'].all()),
                                      max_abs_diff=float(pl['max_abs_diff'].max())),
               cells=relation_counts(pr),
               relations=pr.groupby(['term', 'relation_like_for_like'], dropna=False).size().astype(int)
               .rename('n').reset_index().to_dict('records'), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    _write('step4.json', rec)
    provenance('step4', lock, commits)
    return rec


def probe_last_column(pops: pd.DataFrame) -> pd.DataFrame:
    """The probe's two-readings table, its last column: each population's share against the model flies' own inputs
    on the pattern (viki's step 3), within PROBE_RANGE_TOL."""
    pp = pops.set_index(['step', 'setting', 'term'])
    rows = []
    for k, vals in PROBE['two_readings'].items():
        n, st = k.split('|')
        here = float(pp.loc[(n, st, 'pattern'), 'below']) if (n, st, 'pattern') in pp.index else np.nan
        d = _diff(here, vals[5])
        rows.append(dict(key=_key('probe', 'two_readings', k, 'population_share_own'), step=n, setting=st, here=here,
                         printed=vals[5], max_abs_diff=d, passed=bool(d <= PROBE_RANGE_TOL)))
    return pd.DataFrame(rows)


def relation_counts(pr: pd.DataFrame) -> List[dict]:
    """Per panel (megamat's stages, validation2's six, the control mixtures, the kiwi mixtures) and term: the cells that
    both like-for-like readings hold, by relation, beside the as-scored relation's counts."""
    panel = {**{f'orn->{st}': 'megamat' for st in E.STAGES}, 'orn->validation2/k': 'validation2/k',
             'orn->cmix': 'cmix', 'orn->kmix': 'kmix'}
    out = []
    for (pn, c), g in pr.assign(panel=pr['step'].map(panel)).groupby(['panel', 'term'], sort=False):
        ll = g['relation_like_for_like'].dropna()
        sc = g.loc[ll.index, 'relation_as_scored']
        out.append(dict(panel=pn, term=c, cells=int(len(ll)),
                        **{f'like_for_like_{r}': int((ll == r).sum()) for r in ('agree', 'adjacent', 'oppose')},
                        **{f'as_scored_{r}': int((sc == r).sum()) for r in ('agree', 'adjacent', 'oppose')}))
    return out


def e155_letters_like_for_like(st: pd.DataFrame, pr: pd.DataFrame) -> dict:
    """E155's (a) to (c), (d) and (g) read under the like-for-like pairings, as descriptions (JUDGMENTS 11)."""
    e2 = pd.read_csv(lock_files()['e155_step2'])
    eleven = [x for x in ELEVEN if x not in NO_CLASS]
    m = e2[(e2['step'] == 'kc_claw->kc_soma') & e2['name'].isin(eleven)]
    mega = sorted(m.loc[m['fixed:pattern:cls'] == 'nearer than no step', 'name'])
    ol = outcome_letter(st, pr)
    held = ol['nearer_at_the_averaged_input'] + ol['nearer_as_populations']
    first = 'c' if held else ('a' if mega else 'b')
    return dict(e155_first_like_for_like=first, megamat_somata_as_scored=mega, heldout_like_for_like=held,
                e155_d_like_for_like=letter_d(st)['applies'], e155_g_like_for_like=letter_f(st, pr)['applies'])


def part_score() -> dict:
    """The classes and outcomes: (a) to (c) and (f) from step 4, (d) and (e) from step 2, (i) from step 1, (j) from step 0
    and viki's guards, (g) and (h) from viki's `score_steps_5_6(lock)` where it exists (why recorded where not)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    s1 = json.loads((results_dir() / 'step1.json').read_text())
    s2 = json.loads((results_dir() / 'step2.json').read_text())
    s4p = results_dir() / 'step4.json'
    s4 = json.loads(s4p.read_text()) if s4p.exists() else None
    waits, parts = {}, {}
    for key, mod, fn in (('step3', STEP3_MODULE, 'score_step_3'), ('steps56', STEPS56_MODULE, 'score_steps_5_6')):
        if not (H.HERE / mod).exists():
            waits[key] = f'{mod} is not in this checkout yet'
            continue
        try:
            parts[key] = getattr(_module(mod), fn)(lock)
        except Exception as e:          # the other host's parts; recorded, this module's letters stand
            waits[key] = f'{type(e).__name__}: {e}'
    if s4 is None:
        waits['step4'] = 'step 4 has not run (it waits for viki\'s step 3)'
    v56 = list((parts.get('steps56') or {}).get('outcomes') or [])
    for k, w in ((parts.get('steps56') or {}).get('waits') or {}).items():
        waits[k] = w                               # a step of viki's that has not run (its letter waits)
    j_guard = bool((parts.get('step3') or {}).get('guards_failed')) or \
        bool((parts.get('steps56') or {}).get('guards_failed'))
    letters = ([s4['outcome']['first']] if s4 else [])
    for x in 'defghij':
        if x == 'd' and s2['d']['applies'] or x == 'e' and s2['e']['applies'] or \
                x == 'f' and s4 and s4['f']['applies'] or x == 'i' and s1['i']['applies'] or \
                x in 'gh' and x in v56 or x == 'j' and (not s0.get('identity_passed', True) or j_guard):
            letters.append(x)
    rec = dict(outcomes=letters,
               probe_mismatches=[dict(m, j="marks no cell: the row is a range over viki's step 5, not a cell a class "
                                         "reads") for m in s0.get('probe_mismatches') or []],
               step1=s1, step2=dict(d=s2['d'], e=s2['e']), step4=s4, step3=parts.get('step3'),
               steps56=parts.get('steps56'), waits=waits, outcome_text={x: OUTCOMES[x] for x in letters},
               time=_now(), host=_host(), lock_sha256=lock.get('sha256'))
    _write('classes.json', rec)
    provenance('score', lock, commits)
    return dict(outcomes=letters, waits=waits)


PARTS_CLI: Tuple[str, ...] = ('lock', 'revise', 'step0', 'step1', 'step2', 'step4', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

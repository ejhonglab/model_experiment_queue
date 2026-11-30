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


def lock_contents() -> dict:
    raise NotImplementedError('the stub')


def part_lock() -> dict:
    raise NotImplementedError('the stub')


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
# the parts

def part_step0() -> dict:
    raise NotImplementedError


def part_step1() -> dict:
    raise NotImplementedError


def part_step2() -> dict:
    raise NotImplementedError


def part_step4() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS_CLI: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step2', 'step4', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

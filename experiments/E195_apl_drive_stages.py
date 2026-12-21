#!/usr/bin/env python3
"""E195, APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL
(experiment_priorities.md E195; planned by a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-20 23:45;
proposed and moved in by disco 2026-12-21 00:04 under the idle-host rule; the planner's full text in the shared
directory's notes/E195_idle_host_planner.md). Reads at fixed values named beforehand: no fit, no search, no input
factor, no olfsysm change. Only Pratyush's hemibrain ('first' claws pinned).

The bases: F, the unrefitted family, and A1, the fitted model (E136's), each driving APL by the claws' input
(`pn_claw_to_apl` on) and by the boutons. The arms at each base, every weight and every other option as the base has
them: Sb (`pn_claw_to_apl` off: a KC drives APL only when it spikes, through its KC->APL weights; the boutons' input
kept), S (Sb with the bouton->APL scale at 0, E37's form) and C (the base's drive with the bouton->APL scale at 0). The
drive is set on the built model's olfsysm parameters before any of its simulations (`set_drive`; E10's `base_kws` is
the record of the spike drive's settings: `pn_claw_to_apl` False, the bouton->APL input removed by its scale), the
bouton->APL scale in the read's parameters (`arm_params`).

The read path (`hold_and_run_drive`): the base's start (E171's `start_of`; at the fitted model off megamat E192's
`fitted_panel_start`), E191's `build_context` under one APL (E183's `build_with` on megamat, E184's panel build
otherwise: E191's `build_panel`), the drive set, E191's `hold` (E139's form, E161's `hold_arm`, with E136's wider range
for the tied APL factor, 0.01 to 10), both of the start run's response counts held on its own panel, both conditions
run with every stage saved (E134's `run_stages`), which must give the hold's outputs exactly; the claws read with E90's
reader once part I's claws check (`claws_check_one`) finds it returns olfsysm's own claws under the spike drive.

Waves (the entry's Design): step 0 (no simulation, in the lock: each base's megamat stage error and stages on the
hemibrain's wiring and M1 against each half, its APL16 somata's errors and bands on both, and a prediction per arm);
part I (`part_identity`: four reads on the hemibrain's wiring, each base's own drive on megamat and on the APL16 input
against its saved run with 0 differing counts, and the claws check beside); wave M (12 megamat reads: S at the fitted
model, S at the family, then Sb and C); wave A (the same 12 on the APL16 input); the score and the gates (pure
functions, `part_score`, `part_gates`); the gated wave (at most two final candidates, 28 reads each: megamat and the
APL16 input on the six other wirings, validation2 and the mixtures on all eight). The budget: 84 reads with part I's 4.

Parts (CLI `--part`): lock; copy-lock; step0; identity [--which ...]; plan; list; read --lane <host>-<n> [--reverse]
[--max-rss-gb G] [--waves ...]; score; gates; variants; writeup.

Outputs: results/E195_apl_drive_stages/ (lock.json, read_list.csv, read_list_gated.csv, identity_real.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, refusals/, step0*.{json,csv}, score*.{json,csv},
gates.json, variants.csv, writeup.json and writeup_*.csv: the write-up's tables, no simulation); runs in
outputs/E195_apl_drive_stages/read/ and the archive's data/model_outputs/E195_apl_drive_stages/read/ (E134's step-3
layout, with <tag>_factors.parquet and <tag>_boutons.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part copy-lock # once committed
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part step0     # no simulation (the lock holds it)
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part identity
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part read --lane <host>-<n> [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part score     # no simulation
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part gates     # no simulation; then the lanes again
    ./venv/bin/python -u -m experiments.E195_apl_drive_stages --part writeup   # no simulation; after the score
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import re
import sys
import time
import traceback
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E192_fitted_gains_panels as Q
from kcq import harness as H

EXPERIMENT = 'E195_apl_drive_stages'
SCRIPT = 'experiments/E195_apl_drive_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E195_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from disco 2026-12-20 23:45'
CANONICAL_NAME = "APL driven by the KCs' spikes under the stage target, with and without the boutons' input to APL"
ENTRY = ("experiment_priorities.md item E195 (planned by " + PLANNER + "; proposed and moved in by disco 2026-12-21 "
         "00:04 under the idle-host rule, inside the line of Tom's rulings of 2026-12-14 11:20 and 2026-12-18, under his "
         "rulings of 2026-12-20 10:11 (wirings) and 10:40 (megamat's bar 0.063); verbatim in "
         "notes/E195_idle_host_planner.md, section 3)")
SPEC_NOTE = 'notes/E195_idle_host_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
APL16 = 'apl16'
V2 = 'validation2'
MIXTURES = 'mixtures'
PANELS: Tuple[str, ...] = (PANEL, APL16, V2, MIXTURES)
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0

# the bases (E171's starts): the fitted model first, as the waves read them
FAMILY, FITTED = 'F', 'A1'
BASES: Tuple[str, ...] = (FITTED, FAMILY)
BASE_WORDS: Dict[str, str] = {
    FAMILY: "the unrefitted family (E183's F, E171's base F: the family's saved run on each panel and wiring)",
    FITTED: "the fitted model (E136's A1 at its fitted point; E171's base A1 on megamat, E136's saved A1 runs on the "
            "other panels through E192's fitted_panel_start)",
}
# the wirings (Tom, 2026-12-20 10:11): the screen on the hemibrain's wiring and M1 (E184's and E190's map wirings)
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS
SCREEN_WIRINGS: Tuple[str, ...] = ('real', 'M1')
OTHER_WIRINGS: Tuple[str, ...] = tuple(w for w in ALL_WIRINGS if w not in SCREEN_WIRINGS)
IDENTITY_WIRING = 'real'
# E136's halves of the megamat flies: half a the fit half, half b the held-out half
HALVES: Tuple[str, ...] = ('a', 'b')
HALF_E136: Dict[str, str] = {'a': 'fit', 'b': 'held'}

# ---------------------------------------------------------------------------
# the arms

BASE_ARM = 'base'          # the base's own drive (part I only)
ARMS: Tuple[str, ...] = ('S', 'Sb', 'C')
# an arm's drive: pn_claw_to_apl (olfsysm's mp.kc switch) and whether the bouton->APL scale keeps the base's value
ARM_DRIVES: Dict[str, dict] = {
    BASE_ARM: dict(pn_claw_to_apl=True, boutons_to_apl=True),
    'Sb': dict(pn_claw_to_apl=False, boutons_to_apl=True),
    'S': dict(pn_claw_to_apl=False, boutons_to_apl=False),
    'C': dict(pn_claw_to_apl=True, boutons_to_apl=False),
}
ARM_WORDS: Dict[str, str] = {
    BASE_ARM: "the base's drive: the claws' input (pn_claw_to_apl on) and the boutons'",
    'Sb': "the KCs' spikes with the boutons' input: pn_claw_to_apl off, so a KC drives APL only when it spikes, "
          "through its KC->APL weights; the bouton->APL scale the base's",
    'S': "the KCs' spikes alone: Sb with the bouton->APL scale at 0 (E37's form)",
    'C': "the claws' input alone: the base's drive with the bouton->APL scale at 0",
}
SPIKE_ARMS: Tuple[str, ...] = ('S', 'Sb')
BOUTON_SCALE = 'wPNAPL_scale'      # the bouton->APL scale (olfsysm's rv.pn.wPNAPL_scale)


def arm_params(arm: str, params: Mapping[str, float]) -> Dict[str, float]:
    """An arm's start parameters from its base's (pure): the bouton->APL scale at 0 where the arm drops the boutons'
    input, every other parameter the base's."""
    if arm not in ARM_DRIVES:
        raise ValueError(f'{arm=}')
    p = {k: float(v) for k, v in params.items()}
    if BOUTON_SCALE not in p:
        raise ValueError(f"the base's parameters have no {BOUTON_SCALE}")
    if not ARM_DRIVES[arm]['boutons_to_apl']:
        p[BOUTON_SCALE] = 0.0
    return p


def _form_of(mp) -> dict:
    """The olfsysm options of APL's form that every arm keeps as its base has them."""
    out = dict(apl_inh_divisive=bool(mp.kc.apl_inh_divisive), bouton_inh_divisive=bool(mp.pn.bouton_inh_divisive),
               one_row_per_claw=bool(mp.kc.wPNKC_one_row_per_claw), preset_wPNAPL=bool(mp.pn.preset_wPNAPL),
               preset_wAPLPN=bool(mp.pn.preset_wAPLPN), claw_dynamics=bool(mp.kc.claw_dynamics))
    for k in ('apl_curve_claws', 'apl_curve_boutons'):
        if hasattr(mp.kc, k):
            out[k] = bool(getattr(mp.kc, k))
    for k in ('apl_spike_ref_dt', 'tau_apl2kc', 'apl_taum'):
        if hasattr(mp.kc, k):
            out[k] = float(getattr(mp.kc, k))
    return out


def set_drive(mp, arm: str) -> dict:
    """Sets an arm's drive on a built model's olfsysm parameters before any of its simulations: `mp.kc.pn_claw_to_apl`
    (the bouton->APL scale is a parameter, `arm_params`). Refused (RuntimeError) unless the built model is the base's
    form: APL driven by the claws' input, one row per claw, the boutons' APL weights. Returns the record: the arm, the
    drive set, and the options every arm keeps."""
    if arm not in ARM_DRIVES:
        raise ValueError(f'{arm=}')
    form = _form_of(mp)
    if not bool(mp.kc.pn_claw_to_apl):
        raise RuntimeError("the built model does not drive APL by the claws' input (pn_claw_to_apl): not a base")
    if not form['one_row_per_claw'] or not form['preset_wPNAPL'] or not form['preset_wAPLPN']:
        raise RuntimeError(f"the built model is not the family's form (one row per claw, APL<>bouton weights): {form}")
    d = ARM_DRIVES[arm]
    mp.kc.pn_claw_to_apl = bool(d['pn_claw_to_apl'])
    return dict(arm=arm, pn_claw_to_apl=bool(mp.kc.pn_claw_to_apl), boutons_to_apl=bool(d['boutons_to_apl']), **form)


def check_drive(built, drive: Mapping, params: Mapping[str, float]) -> None:
    """RuntimeError unless, after its runs, the built model still has the drive `set_drive` set and every option it
    recorded, and the held parameters keep the bouton->APL scale at 0 where the arm dropped the boutons' input."""
    mp, rv, _ = built.vars()
    have = dict(pn_claw_to_apl=bool(mp.kc.pn_claw_to_apl), **_form_of(mp))
    bad = {k: (have[k], v) for k, v in drive.items() if k in have and have[k] != v}
    if not drive['boutons_to_apl'] and float(params[BOUTON_SCALE]) != 0.0:
        bad[BOUTON_SCALE] = (float(params[BOUTON_SCALE]), 0.0)
    if bad:
        raise RuntimeError(f"the model's drive changed during its runs (have, set): {bad}")


# ---------------------------------------------------------------------------
# names and the planned reads

WAVES: Dict[str, dict] = {
    'M': dict(words='megamat: three arms, two bases, two wirings', budget=12),
    'A': dict(words='the APL16 input: the same', budget=12),
    'gated': dict(words='at most two final candidates, 28 reads each', budget=56),
}
N_IDENTITY_READS = 4
BUDGET = 84
READ_CAP = BUDGET - N_IDENTITY_READS
GATED = 'gated'
GATE_MAX = 2
GATE_READS = 28
WAVE_PANEL: Dict[str, str] = {'M': PANEL, 'A': APL16}
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'base', 'arm', 'panel', 'wiring', 'listed', 'listed_host',
                                 'listed_commit', 'gate')
LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'base', 'arm', 'panel', 'wiring')


def read_tag(base: str, arm: str, panel: str, wiring: str) -> str:
    """'<base>-<arm>_<panel>_<wiring>', e.g. 'A1-S_megamat_real', 'F-base_apl16_real'."""
    if base not in BASES or arm not in ARM_DRIVES:
        raise ValueError(f'{base=} {arm=}')
    if panel not in PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}')
    return f'{base}-{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(base, arm, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    base, arm = head.split('-', 1)
    if read_tag(base, arm, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return base, arm, panel, wiring


def name_of(base: str, arm: str) -> str:
    """A read set's name for E136's score functions ('A1-S', 'F-Sb'); never 'A1-base', E192's fitted model."""
    if base not in BASES or arm not in ARMS:
        raise ValueError(f'{base=} {arm=}')
    return f'{base}-{arm}'


def _row(wave: str, base: str, arm: str, panel: str, wiring: str, gate: str = '') -> dict:
    return dict(tag=read_tag(base, arm, panel, wiring), wave=wave, base=base, arm=arm, panel=panel, wiring=wiring,
                gate=gate)


def wave_rows(wave: str) -> List[dict]:
    """A screen wave's 12 reads in the entry's order: S at the fitted model, S at the family, then Sb and C (each at
    the fitted model, then the family), each on the hemibrain's wiring, then M1."""
    panel = WAVE_PANEL[wave]
    return [_row(wave, b, a, panel, w) for a in ARMS for b in BASES for w in SCREEN_WIRINGS]


def planned_rows() -> List[dict]:
    """The screen's 24 reads: wave M, then wave A."""
    return wave_rows('M') + wave_rows('A')


IDENTITIES: Tuple[str, ...] = ('Fmegamat', 'A1megamat', 'Fapl16', 'A1apl16')
CLAWS_CHECK = 'claws'
CLAWS_ODORS: Tuple[str, ...] = N.CLAWS_ODORS       # ('eb', '1-8ol'), E191's


def identity_rows() -> Dict[str, dict]:
    """Part I's four reads on the hemibrain's wiring: each base's own drive on megamat and on the APL16 input."""
    return {f'{b}{p}': _row('I', b, BASE_ARM, p, IDENTITY_WIRING) for b in (FAMILY, FITTED) for p in (PANEL, APL16)}


def gate_name(base: str, arm: str) -> str:
    return name_of(base, arm)


def gated_rows(base: str, arm: str) -> List[dict]:
    """A final candidate's 28 reads: megamat and the APL16 input on the six other wirings, then validation2 and the
    mixtures on all eight."""
    g = gate_name(base, arm)
    rows = [_row(GATED, base, arm, p, w, gate=g) for p in (PANEL, APL16) for w in OTHER_WIRINGS]
    rows += [_row(GATED, base, arm, p, w, gate=g) for p in (V2, MIXTURES) for w in ALL_WIRINGS]
    return rows


# ---------------------------------------------------------------------------
# the bars (the entry's)

MEGAMAT_BAR = 0.063             # megamat's stage error, a fall or a rise (Tom, 2026-12-20 10:40)
STAND_IN_BAR = 0.020            # "stands in": megamat's stage error not higher beyond the wirings' 0.020 (cost side)
SE_TIMES = 2.0
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')     # E136's LOSS_STAGES
STAGE_BARS: Dict[str, float] = dict(M.STAGE_BARS)                                # the stages' own spreads
PAY_STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw', 'kc_soma')                # "a stage pays" / "gains"
APL16_KEYS: Dict[str, Tuple[str, str, str]] = {'on': ('apl16', 'apl16', 'on'), 'off': ('apl16', 'apl16', 'off')}
APL16_BARS: Dict[str, float] = {'on': M.PANEL_BARS['apl16 somata, APL on'], 'off': M.PANEL_BARS['apl16 somata, APL off']}
PANEL_BARS: Dict[str, float] = dict(M.PANEL_BARS)                                # validation2, control mixtures, APL16

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E195_apl_drive_stages/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E195_apl_drive_stages/[part] (created), as E192's and E193's."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def gates_path() -> Path:
    return out_dir() / 'gates.json'


def refusals_dir() -> Path:
    d = out_dir() / 'refusals'
    d.mkdir(parents=True, exist_ok=True)
    return d


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb
_put_parquet = M._put_parquet


def _str_keys(x):
    """`x` with every dict key JSON can take: a tuple key (the panels' values are keyed by (panel, stage, APL)) joined
    with '|', any other non-string key as str; for score.json, whose values json.dumps refused."""
    if isinstance(x, Mapping):
        return {('|'.join(map(str, k)) if isinstance(k, tuple) else k if isinstance(k, str) else str(k)): _str_keys(v)
                for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_str_keys(v) for v in x]
    return x


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir() (written through a temporary file; dicts and lists as JSON)."""
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# the read path

def start_of(base: str, wiring: str, panel: str):
    """A read's start: (the base's APL-on parameters, its saved run on the panel and wiring): E171's `start_of`; at the
    fitted model off megamat E192's `fitted_panel_start` (E136's saved A1 run, its coordinates the fitted ones)."""
    if base == FITTED and panel != PANEL:
        return Q.fitted_panel_start(wiring, panel)
    return M._e171().start_of(base, wiring, panel)


def hold_and_run_drive(base: str, arm: str, wiring: str, panel: str, label: str, claw_reader=None) -> dict:
    """A read: the base's model on the panel's input from its start's parameters (`start_of`; E191's `build_context`
    under one APL with the base's four unscaled APL weights, E183's `base_weights`), the arm's drive set (`set_drive`)
    and its bouton->APL scale (`arm_params`), both response counts of the start run held (E191's `hold` with E136's
    wider range for the tied APL factor), both conditions run with every stage saved and the claws read by
    `claw_reader` (E90's by default), which must give the hold's outputs exactly; the drive checked after the runs
    (`check_drive`). Returns E191's dict (out, hold, params, params_off, targets, read_targets, built, start_run,
    start_params, thresholds, weights, base_weights, W, form, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E183 = M._e161(), M._e183()
    t0 = time.time()
    with M._family_module() as F:
        rlock = R.require_lock()
        p_base, start = start_of(base, wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    bw, W = E183.base_weights(base, wiring)
    built, _, _ = N.build_context(base, wiring, panel, p_base, bw, W)
    mp, _, _ = built.vars()
    drive = set_drive(mp, arm)
    p0 = arm_params(arm, p_base)
    hd = N.hold(built, p0, targets[:2], size, label, True)
    if int(hd['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hd['on'][0].size} entries, the saved run {size}")
    p, poff = dict(hd['params']), dict(hd['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff, claw_reader=claw_reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hd[c][1]) or B._differ(out[c]['responses'], hd[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    check_drive(built, drive, p)
    _, rv, _ = built.vars()
    return dict(out=out, hold=hd, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, base_params=dict(p_base),
                thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), weights={c: bw[c] for c in E183.CELLS},
                base_weights=bw, W=W, form=drive, seconds=round(time.time() - t0, 1),
                peak_rss_gb=M._e187()._peak_rss_gb())


def claws_state(lock: Mapping) -> str:
    """Part I's claws check under the lock: 'exact', 'failed' or 'missing'."""
    return identity_state(lock, (CLAWS_CHECK,))


def claw_reader_for(arm: str, lock: Mapping):
    """The claws' reader of a read: E90's subtractive reader (None) under the base's drive and C; under the spike drive
    (S, Sb) the same once part I's claws check is exact. RuntimeError otherwise: the entry's fallback (olfsysm's saved
    claw states) needs a build that saves them and is written only if the check fails (OPEN_POINTS 'claws')."""
    if arm not in SPIKE_ARMS:
        return None
    st = claws_state(lock)
    if st != 'exact':
        raise RuntimeError(f"the claws check under the spike drive is {st}: E90's reader is not shown to return "
                           "olfsysm's claws; the arm's claws have no reading")
    return None


def run_read(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """One listed read without claiming or saving (`hold_and_run_drive` with the claws' reader of its arm)."""
    lock = lock if lock is not None else require_lock(check_git=False)
    base, arm, wiring, panel = str(row['base']), str(row['arm']), str(row['wiring']), str(row['panel'])
    return hold_and_run_drive(base, arm, wiring, panel, f"E195 {row['tag']}", claw_reader_for(arm, lock))


# ---------------------------------------------------------------------------
# part I

def claws_check_one(arms: Sequence[str] = SPIKE_ARMS, base: str = FAMILY, wiring: str = IDENTITY_WIRING,
                    odors: Sequence[str] = CLAWS_ODORS) -> dict:
    """'claws': E90's claw reader under the spike drive against olfsysm's own claws on two odors (E191's `claws_check`
    under one APL, which kcq.apl_units' unit builder refuses with pn_claw_to_apl off): the base on the megamat input
    restricted to `odors`, built with olfsysm's dynamics recorded (return_dynamics, delete_pretime off) and the base's
    four weights set in place, each arm's drive and bouton->APL scale set, run at the base's held megamat point; E90's
    `claw_inputs` of the run's bouton rates and APL's activity at the step before against olfsysm's claw_sims at every
    step after the first, and the KC->APL synapse current (Is_sims) beside, nonzero under the spike drive. 'exact' when
    every arm's claw values agree to 1e-9 of their largest."""
    from pyolfsysm.mb_model import get_sim_var
    from experiments import E134_population_baseline as B
    from experiments import E90_model_stages as E90
    E171, E183 = M._e171(), M._e183()
    t0 = time.time()
    p_base, _ = E171.start_of(base, wiring, PANEL)
    bw, W = E183.base_weights(base, wiring)
    orn = B.panel_input(PANEL)
    cols = [c for c in orn.columns if H.odor_abbrev(c) in set(odors)]
    if len(cols) != len(odors):
        raise RuntimeError(f'{odors}: {len(cols)} columns of the megamat input')
    Wm = W.to_numpy(dtype=float)
    res = dict(base=base, wiring=wiring, odors=[H.odor_abbrev(c) for c in cols], arms={})
    for arm in arms:
        kws = dict(E171.base_kws(base, wiring, PANEL) or {}, return_dynamics=True, delete_pretime=False)
        built = B.build_family(wiring, PANEL, dict(p_base), orn=orn[cols], extra_kws=kws)
        cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
        for name in E183.CELLS:
            c = cells[name].cell_contents
            c[...] = np.asarray(bw[name].to_numpy(dtype=float)).reshape(c.shape)
        mp, rv, _ = built.vars()
        drive = set_drive(mp, arm)
        p = arm_params(arm, p_base)
        built.sim(dict(p))
        btn = get_sim_var(rv.pn, 'bouton_sims')
        inh = get_sim_var(rv.kc, 'inh_sims')
        claws = get_sim_var(rv.kc, 'claw_sims')
        try:
            Is = get_sim_var(rv.kc, 'Is_sims')
            is_max = float(max(np.max(np.abs(np.asarray(Is[i]))) for i in range(len(cols))))
        except Exception as e:      # beside, a description
            is_max = f'{type(e).__name__}: {e}'[:200]
        wk = np.asarray(rv.kc.wAPLKC, dtype=float).ravel()
        r = dict(drive=drive, params=p, claw_values_differ=0, claw_max_abs_diff=0.0, claw_max_abs=0.0,
                 steps_compared=0, apl_max=0.0, Is_sims_max_abs=is_max)
        for i in range(len(cols)):
            b = np.asarray(btn[i])
            ok = np.flatnonzero(~np.isnan(b).any(axis=0))
            ok = ok[ok >= 1]
            a = np.asarray(inh[i]).ravel()
            x = E90.claw_inputs(Wm, b[:, ok], a[ok - 1], wk)
            c = np.asarray(claws[i])[:, ok]
            r['claw_values_differ'] += int((x != c).sum())
            r['claw_max_abs_diff'] = max(r['claw_max_abs_diff'], float(np.max(np.abs(x - c))))
            r['claw_max_abs'] = max(r['claw_max_abs'], float(np.max(np.abs(c))))
            r['apl_max'] = max(r['apl_max'], float(np.max(a)))
            r['steps_compared'] += int(len(ok))
        r['exact'] = bool(r['steps_compared'] > 0 and
                          r['claw_max_abs_diff'] <= 1e-9 * max(r['claw_max_abs'], 1e-300))
        res['arms'][arm] = r
        del built, cells, rv, btn, inh, claws
        gc.collect()
    res['exact'] = bool(res['arms'] and all(r['exact'] for r in res['arms'].values()))
    res['seconds'] = round(time.time() - t0, 1)
    return res


def identity_read(key: str) -> dict:
    """One of part I's four: the base's own drive through this experiment's read path on the hemibrain's wiring
    (`hold_and_run_drive` with the arm 'base'), against the base's saved run on that panel (the run the hold starts
    from). Exact with 0 differing spike counts and responses with APL on and off (the entry's); the hold's factors
    and the parameters' equality with the start's beside."""
    row = identity_rows()[key]
    rr = hold_and_run_drive(row['base'], BASE_ARM, IDENTITY_WIRING, row['panel'], f'E195 identity {key}')
    start = rr['start_run']
    rec = dict(against=start.tag, against_source=getattr(start, 'source', None),
               differ=Q.counts_differ(rr['out'], start), thr_factor=float(rr['hold']['thr_factor']),
               apl_factor=float(rr['hold']['apl_factor']), hold_n_sims=int(rr['hold']['n_sims']),
               targets=[int(x) for x in rr['targets'][:2]], read_targets=[int(x) for x in rr['read_targets'][:2]],
               params_equal_start=_js(rr['params']) == _js(rr['start_params']), drive=rr['form'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


IDENTITY_FUNCS = {
    'Fmegamat': lambda: identity_read('Fmegamat'), 'A1megamat': lambda: identity_read('A1megamat'),
    'Fapl16': lambda: identity_read('Fapl16'), 'A1apl16': lambda: identity_read('A1apl16'),
    CLAWS_CHECK: claws_check_one,
}


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those either was amended from (E190's `_lock_chain`)."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def part_identity(which: Sequence[str] = IDENTITIES + (CLAWS_CHECK,), write: bool = True) -> dict:
    """Part I: each of `which` (the four reads and the claws check), written to identity_real.json as it ends, merged
    with the others' records made under the same lock."""
    lock = require_lock()
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(IDENTITY_FUNCS[k]())
        except (RuntimeError, ValueError, FileNotFoundError, AssertionError, NotImplementedError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False,
                     traceback=traceback.format_exc()[-4000:])
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E195 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in IDENTITIES + (CLAWS_CHECK,) if x in rec}
        if write:
            _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = IDENTITIES) -> str:
    """'exact' (each of `which` exact under the lock: by default part I's four reads, each with 0 differing counts),
    'failed' (any failed) or 'missing'."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec:
        return 'missing'
    chain = _lock_chain(lock)
    ex = []
    for k in which:
        r = rec.get(k) or {}
        ex.append(r.get('exact') if (r.get('lock_sha256') or rec.get('lock_sha256')) in chain else None)
    if any(x is False for x in ex):
        return 'failed'
    return 'exact' if all(x is True for x in ex) else 'missing'


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

READ_LIST = 'read_list.csv'
READ_LIST_GATED = 'read_list_gated.csv'


def _read_list_file(name: str) -> pd.DataFrame:
    p = out_dir() / name
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def read_list() -> pd.DataFrame:
    """Every listed row: read_list.csv, then the gated wave's read_list_gated.csv (the folder made `fresh` first), every
    column as text but 'order'."""
    fresh(out_dir())
    parts = [_read_list_file(READ_LIST), _read_list_file(READ_LIST_GATED)]
    got = [p for p in parts if len(p)]
    if not got:
        return parts[0]
    return pd.concat(got, ignore_index=True) if len(got) > 1 else got[0]


def _list_file_of(row: Mapping) -> str:
    return READ_LIST_GATED if str(row.get('wave', '')) == GATED else READ_LIST


def append_reads(rows: Sequence[dict], cap: int = READ_CAP, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to the read list after the last (a gated row to read_list_gated.csv; a tag listed before kept as it
    is), refusing past the cap (80 listed, 84 with part I's four), a wave's budget or a gate's 28. Returns the list."""
    budgets = {w: int(d['budget']) for w, d in WAVES.items()} if budgets is None else dict(budgets)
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
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    gated = df[df['wave'] == GATED]
    if len(gated):
        per_gate = gated.groupby('gate').size().to_dict()
        over.update({f'gate {g}': n for g, n in per_gate.items() if n > GATE_READS})
        if len(per_gate) > GATE_MAX:
            over['gates'] = len(per_gate)
    if len(df) > int(cap) or over:
        raise RuntimeError(f"the read list would pass the cap ({len(df)} of {cap}) or a wave's budget ({over})")
    files = np.array([_list_file_of(r) for r in df.to_dict('records')], dtype=object)
    for name in (READ_LIST, READ_LIST_GATED):
        if not any(_list_file_of(r) == name for r in new):
            continue
        tmp = out_dir() / f'.{name}.{_host()}.{os.getpid()}.tmp'
        df[files == name][list(LIST_COLUMNS)].to_csv(tmp, index=False)
        os.replace(tmp, out_dir() / name)
    return df


def reads_table() -> pd.DataFrame:
    """The done reads: every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first), with
    a 'tag' column."""
    fresh(out_dir())
    fs = [pd.read_csv(f, float_precision='round_trip') for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read by its tag (E134's step-3 layout; this experiment's read folders by default), None if absent."""
    from kcq import stage_readings as R
    dirs = list(dirs) if dirs is not None else read_dirs()
    fresh(*dirs)
    try:
        return R.load_step3_run(tag, dirs=dirs)
    except (FileNotFoundError, ValueError):
        return None


def load_gates() -> dict:
    fresh(out_dir())
    return _read_json(gates_path()) or {}


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read of waves M and A is one of the lock's planned reads with the lock's wave,
    base, arm, panel and wiring, and every gated read is one its gate listed (gates.json: a candidate's tags)."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    gates = None
    for r in rl.to_dict('records'):
        if str(r['wave']) == GATED:
            gates = load_gates() if gates is None else gates
            g = (gates.get('candidates') or {}).get(str(r.get('gate', '')))
            if not g or str(r['tag']) not in set(g.get('tags') or []):
                raise RuntimeError(f"{r['tag']}: a gated read that its gate did not list")
            b, a, p, w = parse_tag(str(r['tag']))
            if (b, a, p, w) != (str(r['base']), str(r['arm']), str(r['panel']), str(r['wiring'])):
                raise RuntimeError(f"{r['tag']}: its row is not its tag's")
            continue
        f = fixed.get(r['tag'])
        if f is None or any(str(f[k]) != str(r[k]) for k in LIST_KEYS if k != 'tag'):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I (E193's): at the fitted model E171's of A1 and, off
    megamat, E192's amendment a1's three (its panel path); the family on validation2 E183's panel identity; part I's
    four check the two bases on megamat and the APL16 input themselves."""
    base, panel = str(row['base']), str(row['panel'])
    out = M.identities_of_record(dict(context=base, panel=panel))
    if base == FAMILY and panel in (PANEL, APL16):
        out = {}
    if base == FITTED and panel not in (PANEL, APL16):
        try:
            out['E192 a1'] = Q.identity_state(Q.require_lock(check_git=False), Q.A1_IDENTITIES)
        except PermissionError as e:
            out['E192 a1'] = f'not readable ({e})'
    return out


def row_ready(row: Mapping, lock: Mapping) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: part I's four exact under the lock (a failed one is outcome (z)
    and stops everything); a read under the spike drive the claws check exact too; a gated read its gate in gates.json;
    the identities of record it stands on (`identities_of_record`)."""
    st = identity_state(lock)
    if st != 'exact':
        return False, f'part I is {st}'
    if str(row['arm']) in SPIKE_ARMS:
        cs = claws_state(lock)
        if cs != 'exact':
            return False, f'the claws check under the spike drive is {cs}'
    if str(row.get('wave', '')) == GATED:
        g = (load_gates().get('candidates') or {}).get(str(row.get('gate', '')))
        if not g or str(row['tag']) not in set(g.get('tags') or []):
            return False, 'its gate has not listed it'
    for k, s in identities_of_record(row).items():
        if s != 'exact':
            return False, f'{k} is {s}'
    return True, ''


ROW_META: Tuple[str, ...] = ('wave', 'base', 'arm', 'panel', 'wiring', 'gate')


def _in_memory(rr: Mapping) -> SimpleNamespace:
    """A read in memory as the parts of a saved run E191's `bouton_share` reads."""
    return SimpleNamespace(conditions=rr['out'])


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv (the absolute parameters with APL on and off, the hold's factors and
    bounds, the rates, the co-response at megamat's somata, the boutons' share of APL's inhibition of the claws' drive,
    APL's mean activity in the response window) and its provenance (H.model_provenance) in
    provenance_read_<host>_<lane>.json (E192's and E193's `save_read` with this experiment's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183, F = M._e161(), M._e183(), M._e136()
    tag = str(row['tag'])
    base, arm, wiring, panel = str(row['base']), str(row['arm']), str(row['wiring']), str(row['panel'])
    out, hd, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    drive = rr['form']
    info = _js(dict(model='C2', reading='read', experiment=EXPERIMENT, tag=tag, **meta, start=base, drive=drive,
                    form=drive, arm_words=ARM_WORDS[arm], params=p, params_off=poff, start_params=rr['start_params'],
                    base_params=rr.get('base_params'), start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                    apl_bracket=list(N.GAIN_APL_BRACKET),
                    hold={k: v for k, v in hd.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    if base == FITTED and panel != PANEL:
        st = rr['start_run']
        info.update(path="E192's fitted_panel_start: E136's saved A1 run on the panel and wiring",
                    start_run_json_sha256=next((f.get('sha256') for f in getattr(st, 'files', None) or []
                                                if str(f.get('path', '')).endswith(f'{st.tag}_run.json')), None))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    rec = dict(tag=tag, **meta, start=base, pn_claw_to_apl=bool(drive['pn_claw_to_apl']),
               boutons_to_apl=bool(drive['boutons_to_apl']), hold_form=E161.HOLD_FORM,
               apl_bracket=json.dumps(list(N.GAIN_APL_BRACKET)),
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()},
               **{f'base_{k}': float(v) for k, v in (rr.get('base_params') or {}).items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
        apl = out[c].get('apl')
        if apl is not None and len(apl):
            rec[f'apl_win_mean_{c}'] = float(apl['win'].to_numpy(dtype=float).mean())
    co = {}
    if panel == PANEL:
        co = E183.read_coresponse(rr, tag, wiring)
        rec['bouton_share'] = N.bouton_share(_in_memory(rr), wiring)
    elif panel == V2:
        co = E183.read_coresponse(rr, tag, wiring, panel, M._e189().V2_CO_READING)
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hd['thr_factor'], apl_factor=hd['apl_factor'], at_bound_thr=hd['at_bound_thr'],
               at_bound_apl=hd['at_bound_apl'], hold_n_sims=hd['n_sims'],
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS}, **co,
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               drive=drive, params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def _from_olfsysm(tb) -> bool:
    """Whether a traceback passes through olfsysm or pyolfsysm (where a refusal of the spike drive would be raised)."""
    return any('/pyolfsysm/' in str(fr.filename).replace('\\', '/') for fr in traceback.extract_tb(tb))


def record_refusal(row: Mapping, exc: BaseException, lane: str) -> Path:
    """refusals/<tag>.json: a read under the spike drive that olfsysm or pyolfsysm refused (outcome (z), pending the
    note's reading of the error)."""
    p = refusals_dir() / f"{row['tag']}.json"
    _write_json(p, dict(tag=str(row['tag']), base=str(row['base']), arm=str(row['arm']), panel=str(row['panel']),
                        wiring=str(row['wiring']), error=f'{type(exc).__name__}: {exc}'[:2000],
                        traceback=''.join(traceback.format_exception(type(exc), exc, exc.__traceback__))[-6000:],
                        host=_host(), lane=lane, time=_now(), **_commits()))
    return p


def refusals() -> List[dict]:
    d = out_dir() / 'refusals'
    fresh(out_dir())
    return [_read_json(p) for p in sorted(d.glob('*.json'))] if d.exists() else []


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`: claim.json with the host, lane,
    pid and time; None if done or claimed elsewhere; released on failure), refused unless it is ready (`row_ready`).
    A read under the spike drive that olfsysm or pyolfsysm refuses is recorded (`record_refusal`) before the error
    stops the lane. Prints its completion line."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E195 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row, lock)
        out = save_read(row, rr, lane, lock)
        print(f"E195 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, rate on {out['rate_on']:.4f} / off "
              f"{out['rate_off']:.4f}, hold x{out['thr_factor']:.4g} / x{out['apl_factor']:.4g} in "
              f"{out['hold_n_sims']} simulations{' (at a bound)' if out['at_bound_thr'] or out['at_bound_apl'] else ''}",
              flush=True)
        del rr
        gc.collect()
        return out
    except BaseException as e:
        B.release(tag, root=out_dir())
        if str(row['arm']) in SPIKE_ARMS and isinstance(e, Exception) and _from_olfsysm(e.__traceback__):
            print(f'E195 {tag}: refused by olfsysm under the spike drive, recorded as {record_refusal(row, e, lane)}',
                  flush=True)
        raise


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `waves` where given), by claims, skipping
    what is done, claimed elsewhere or not ready, under the committed lock and an exact part I (a failed one stops the
    lane: outcome (z)). The list is read again when the lane reaches its end; the lane ends when none is left to it.
    After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads
    made."""
    lock = require_lock()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E195's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f'E195 lane {lane}: part I is not recorded exact under this lock; no read runs yet')
        return 0
    if refusals():
        raise RuntimeError("olfsysm refused the spike drive with a base's options (outcome (z), refusals/); no read runs")
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        if waves:
            rl = rl[rl['wave'].isin(waves)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock)[0]]
        if not todo:
            if rows:
                log(f'E195 lane {lane}: {len(rows)} listed reads not ready here ({row_ready(rows[0], lock)[1]})')
            break
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, reclaim, set(reads_table()['tag'].astype(str)))
        if out is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E195 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E195 lane {lane}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by wave and state."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    if len(rl):
        log(rl.groupby(['wave', 'panel', 'state']).size().to_string())
        log(f"{len(rl)} reads listed of the cap {READ_CAP} ({BUDGET} with part I's {N_IDENTITY_READS})")
    else:
        log('E195: no reads listed')
    return rl


def part_plan(log=print) -> pd.DataFrame:
    """Lists the lock's planned reads (no simulation), in its order: wave M, then wave A; a lane takes none before part
    I is exact (`row_ready`)."""
    lock = require_lock()
    rows = [dict(r) for r in (lock.get('reads') or {}).get('planned') or []]
    rl = append_reads(rows)
    check_listed(rl, lock)
    log(f'E195 plan: {len(rl)} reads listed ({rl.groupby("wave").size().to_dict()}); part I is '
        f'{identity_state(lock)}, the claws check {claws_state(lock)}')
    return rl


# ---------------------------------------------------------------------------
# the score's reading of the saved runs (E136's, through its registered variants)

FITTED_NAME = Q.FITTED_NAME          # 'A1-base': the fitted model's own runs (E192's loader)


def base_name(base: str) -> str:
    """The name a base is scored under: E136's family, or E192's fitted model."""
    return M._e136().FAMILY if base == FAMILY else FITTED_NAME


def name_loader(base: str, arm: str):
    """E136's loader of a read set's runs (this experiment's reads)."""
    def load(pt, claw_after: bool = False):
        try:
            return load_run(read_tag(base, arm, pt.panel, pt.wiring))
        except ValueError:
            return None
    return load


def all_loaders() -> Dict[str, object]:
    """Every name the score reads: the six read sets and the fitted model's own runs (E192's `fitted_loader`, resolved
    outside `registered`, which points E136's out_dir at this experiment's folder)."""
    out = {name_of(b, a): name_loader(b, a) for b in BASES for a in ARMS}
    out[FITTED_NAME] = Q.fitted_loader()
    return out


@contextlib.contextmanager
def registered(loaders: Mapping[str, object]):
    """E136's module (E139's measure) with `loaders` registered as its variants and its outputs in this experiment's
    folder, for the block (E192's `registered` with this experiment's folder)."""
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            yield F
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)


def megamat_values(F, names: Sequence[str], wirings: Sequence[str] = SCREEN_WIRINGS, halves: Sequence[str] = HALVES,
                   views='measure') -> Dict[str, Dict[str, Dict[str, Dict[str, float]]]]:
    """Per name and half ('a', 'b') its megamat values on each wiring (E136's `score_megamat` and `megamat_values`: the
    stage error 'stage' and each stage's population error), strength by odor unless `views`; a name whose runs are not
    all there is left out at that half."""
    F0 = M._e136()
    out: Dict[str, Dict[str, Dict[str, Dict[str, float]]]] = {}
    for n in names:
        for h in halves:
            sc = F.score_megamat(n, F0.LOSS_STAGES, HALF_E136[h], list(wirings), views=views)
            if sc is not None:
                out.setdefault(n, {})[h] = F.megamat_values(sc, F0.LOSS_STAGES, list(wirings))
    return out


def panel_values_of(F, names: Sequence[str], wirings: Sequence[str] = SCREEN_WIRINGS
                    ) -> Dict[str, Dict[Tuple[str, str, str], Dict[str, float]]]:
    """Per name its KC-soma errors on the held-out panels read on `wirings` (E136's `score_panels` and `panel_values`:
    per (input, panel, condition) each wiring's population error); a panel whose runs are not all there is empty."""
    out = {}
    for n in names:
        rows = F.score_panels(n, wirings=list(wirings))
        out[n] = F.panel_values(rows, n) if len(rows) else {}
    return out


APL16_ROWS = 'score_apl16.csv'


def apl16_rows(F, tags: Sequence[str], times: Mapping[str, str], loader=None, log=print,
               cache_name: str = APL16_ROWS) -> pd.DataFrame:
    """Every APL16 read's bands and APL-effect statistics (E193's `apl16_rows`: E67's full_row, E136's
    `apl16_realism`, the largest counts, E139's calibrated `apl_effect_parts` prefixed cal_), cached in
    `cache_name` (score_apl16.csv) by tag and its read's time; a 'Realism flag:' line for every flagged read.
    `loader(tag)` gives a run (this experiment's by default; the bases' saved runs are read under the tags
    'base:<base>_apl16_<wiring>')."""
    from experiments import E139_normalization_ladder as E139
    from experiments.E67_apl_effect_fits import full_row
    from kcq import stage_readings as R
    loader = load_run if loader is None else loader
    p = out_dir() / cache_name
    old = pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag', 'read_time'])
    cache = {str(r['tag']): r for r in old.to_dict('records')
             if str(r.get('read_time')) == str(times.get(str(r['tag'])))}
    rows, n_new = [], 0
    for tag in tags:
        if tag in cache:
            rows.append(cache[tag])
            continue
        run = loader(tag)
        if run is None:
            continue
        o = {c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in R.CONDITIONS}
        wiring = str(tag).rsplit('_', 1)[-1]
        row = dict(tag=tag, name=str(tag).rsplit('_', 2)[0], wiring=wiring, read_time=times.get(tag), **full_row(o))
        row.update(F.apl16_realism(o['on'][0], o['off'][0]))
        for c in R.CONDITIONS:
            row[f'max_count_{c}'] = float(o[c][1].to_numpy(dtype=float).max())
        try:
            row.update({f'cal_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(run)).items()})
        except Exception as e:      # a reading beside; the row says what it could not read
            row['cal_failed'] = f'{type(e).__name__}: {e}'[:300]
        rows.append(row)
        n_new += 1
    df = pd.DataFrame(rows)
    if n_new:
        _write_csv(df, cache_name)
    for r in rows:
        fl = r.get('realism_flag')
        if is_flag(fl):
            log(f"Realism flag: E195 {r['tag']} on the APL16 input, {r['wiring']}: {fl}")
    log(f'E195 score: {len(rows)} APL16 reads ({n_new} new)')
    return df


def is_flag(x) -> bool:
    """Whether a realism_flag cell holds a flag (pure)."""
    return isinstance(x, str) and bool(x) and x not in ('nan', 'None', 'False', '')


def base_loader(F):
    """A loader of the bases' saved runs by their score tags 'base:<base>_<panel>_<wiring>', inside `registered` with
    the fitted model's name (E136's `load_read` of the family's name or E192's fitted model's: the runs every read's
    hold starts from; E171's start_of and E192's fitted_panel_start would look for A1's fit record in this experiment's
    folder there)."""
    def load(tag: str):
        head, panel, wiring = str(tag).rsplit('_', 2)
        base = head.split(':', 1)[1]
        return F.load_read(F.ReadPoint(base_name(base), panel, wiring, None))
    return load


# ---------------------------------------------------------------------------
# the score's pure functions

def per_wiring_changes(arm: Mapping[str, Mapping[str, float]], base: Mapping[str, Mapping[str, float]], key: str,
                       wirings: Sequence[str]) -> Optional[dict]:
    """The per-wiring change of `key` (arm minus base on the same wiring and flies), its mean and standard error (the SD
    over sqrt(n)); None where a wiring is missing on either side (pure)."""
    if not all(w in arm and w in base for w in wirings):
        return None
    d = {w: float(arm[w][key]) - float(base[w][key]) for w in wirings}
    x = np.asarray(list(d.values()), dtype=float)
    se = float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0
    return dict(changes=d, change=float(x.mean()), se=se, n=len(x))


def megamat_class(changes: Mapping[str, Optional[Mapping]], bar: float = MEGAMAT_BAR) -> dict:
    """"Falls" / "rises" of megamat's stage error (pure): `changes` per half ('a', 'b') `per_wiring_changes` of 'stage'
    on the two wirings; falls where every change (both wirings, both halves) is below -bar, rises where every one is
    above +bar; a near-tie where some but not all are (the wirings or the halves disagree: named, it turns no letter).
    None while a half is missing."""
    if any(changes.get(h) is None for h in HALVES):
        return dict(falls=None, rises=None, near_ties=[], read=False)
    vals = [v for h in HALVES for v in changes[h]['changes'].values()]
    below, above = [v < -bar for v in vals], [v > bar for v in vals]
    near = []
    if any(below) and not all(below):
        near.append('falls')
    if any(above) and not all(above):
        near.append('rises')
    return dict(falls=bool(all(below)), rises=bool(all(above)), near_ties=near, read=True,
                mean_change=float(np.mean(vals)), changes={h: changes[h]['changes'] for h in HALVES})


def stage_class(changes_b: Mapping[str, Optional[Mapping]], bars: Mapping[str, float] = STAGE_BARS,
                stages: Sequence[str] = PAY_STAGES) -> dict:
    """"A stage pays" / "a stage gains" (pure): per stage of `stages` its `per_wiring_changes` against half b on the two
    wirings; it pays where both are above its spread, gains where both are below minus its spread; "a stage gains" only
    with no stage paying (a lead); a near-tie where the wirings disagree. None while a stage is missing."""
    if any(changes_b.get(s) is None for s in stages):
        return dict(pays=None, gains=None, pays_on=[], gains_on=[], near_ties=[], read=False)
    pays, gains, near = [], [], []
    for s in stages:
        v = list(changes_b[s]['changes'].values())
        up, down = [x > bars[s] for x in v], [x < -bars[s] for x in v]
        if all(up):
            pays.append(s)
        elif any(up):
            near.append(f'{s} pays')
        if all(down):
            gains.append(s)
        elif any(down):
            near.append(f'{s} gains')
    return dict(pays=bool(pays), pays_on=pays, gains=bool(gains and not pays), gains_on=gains, near_ties=near,
                read=True, changes={s: changes_b[s]['changes'] for s in stages})


def apl16_class(arm_v: Mapping[str, Mapping[str, float]], base_v: Mapping[str, Mapping[str, float]],
                wirings: Sequence[str] = SCREEN_WIRINGS, bars: Mapping[str, float] = APL16_BARS) -> dict:
    """"The APL16 somata pay" (pure): `arm_v` / `base_v` per condition ('on', 'off') each wiring's KC-soma error; they
    pay where the error is higher beyond 0.051 with APL on, or beyond 0.090 with APL off, on both wirings; a near-tie
    where the wirings disagree. None while a wiring is missing."""
    out, pays, near = {}, [], []
    for c, bar in bars.items():
        a, b = arm_v.get(c) or {}, base_v.get(c) or {}
        if not all(w in a and w in b for w in wirings):
            return dict(pays=None, pays_on=[], near_ties=[], read=False)
        d = {w: float(a[w]) - float(b[w]) for w in wirings}
        out[c] = d
        up = [x > bar for x in d.values()]
        if all(up):
            pays.append(c)
        elif any(up):
            near.append(f'APL {c} pays')
    return dict(pays=bool(pays), pays_on=pays, near_ties=near, read=True, changes=out)


def bands_class(flags: Mapping[str, object], wirings: Sequence[str] = SCREEN_WIRINGS) -> dict:
    """The four realism bands on the APL16 reads of `wirings` (pure): kept where every read is there with no flag;
    None while one is missing."""
    if not all(w in flags for w in wirings):
        return dict(kept=None, flags={}, read=False)
    fl = {w: flags[w] for w in wirings if is_flag(flags[w])}
    return dict(kept=not fl, flags=fl, read=True)


def screen_row(name: str, mega: Mapping, stages_b: Mapping, apl: Mapping, bands: Mapping, no_class: bool) -> dict:
    """An arm's screen classes at its base (pure on the classes above): megamat's fall and rise, a stage's pay and gain,
    the APL16 somata's pay, the bands, and "may stand in" (S or Sb: neither falls nor rises, no stage pays, the APL16
    somata do not pay, all four bands kept on both wirings); 'no_class' where a hold ended at a bound ("cannot be held":
    named, with no class); 'complete' once every class is read."""
    base, arm = name.split('-', 1)
    r = dict(name=name, base=base, arm=arm, spike=arm in SPIKE_ARMS, no_class=bool(no_class), megamat=mega,
             stages=stages_b, apl16=apl, bands=bands)
    r['complete'] = bool(no_class or (mega.get('read') and stages_b.get('read') and apl.get('read')
                                      and bands.get('read')))
    if no_class:
        r.update(falls=None, rises=None, stage_pays=None, stage_gains=None, apl16_pays=None, may_stand_in=None,
                 near_ties=[])
        return r
    r.update(falls=mega.get('falls'), rises=mega.get('rises'), stage_pays=stages_b.get('pays'),
             stage_gains=stages_b.get('gains'), apl16_pays=apl.get('pays'),
             near_ties=list(mega.get('near_ties') or []) + list(stages_b.get('near_ties') or []) +
             list(apl.get('near_ties') or []))
    if arm not in SPIKE_ARMS:
        r['may_stand_in'] = None
    elif not r['complete']:
        r['may_stand_in'] = None
    else:
        r['may_stand_in'] = bool(r['falls'] is False and r['rises'] is False and r['stage_pays'] is False
                                 and r['apl16_pays'] is False and bands.get('kept') is True)
    return r


def entry_order(name: str) -> int:
    """A read set's place in the entry's order (S, Sb, C; the fitted model before the family)."""
    base, arm = name.split('-', 1)
    return ARMS.index(arm) * len(BASES) + BASES.index(base)


def gate_choice(rows: Mapping[str, Mapping]) -> Optional[dict]:
    """The final candidates (pure on the screen rows), decided once every arm's screen is complete: at most two, an arm
    that falls first (the largest mean fall first; ties in the entry's order), then an arm that may stand in (S before
    Sb, the fitted model before the family). None while a screen row is not complete."""
    names = [name_of(b, a) for b in BASES for a in ARMS]
    if any(not (rows.get(n) or {}).get('complete') for n in names):
        return None
    falls = [n for n in names if rows[n].get('falls') is True]
    falls.sort(key=lambda n: (float(rows[n]['megamat'].get('mean_change', 0.0)), entry_order(n)))
    stand = sorted([n for n in names if rows[n].get('may_stand_in') is True and n not in falls], key=entry_order)
    chosen = (falls + stand)[:GATE_MAX]
    why = []
    for n in chosen:
        why.append(f"{n}: {'falls' if n in falls else 'may stand in'}")
    return dict(open=bool(chosen), chosen=chosen, falls=falls, may_stand_in=stand,
                why='; '.join(why) if why else 'no arm falls and none may stand in: no gated read')


def t_fall(change: Optional[Mapping], bar: float = MEGAMAT_BAR) -> dict:
    """"Holds"' first clause (pure): on T against half b megamat's stage error lower than the base's by more than the
    bar and twice its standard error; a near-tie where a margin is inside twice the standard error."""
    if change is None:
        return dict(falls=None, near_tie=None)
    ch, se = float(change['change']), float(change['se'])
    return dict(falls=bool(ch < -bar and -ch > SE_TIMES * se), change=ch, se=se,
                near_tie=bool(abs(ch + bar) <= SE_TIMES * se))


def eight_class(kind: str, tfall: Optional[Mapping], guard: Optional[Mapping], panels: Optional[Mapping],
                flags: Mapping[str, object], bar_cost: float = STAND_IN_BAR) -> dict:
    """A final candidate's class on the eight wirings (pure): 'holds' (`kind` 'falls': `t_fall` falls, no megamat stage
    worse beyond its own spread (E191's `guard_record`: E139's stages' clause, its 0.020 on megamat's fall not read),
    no held-out panel worse beyond its own spread and every band kept (E192's `panel_classes`)) or 'stands in' (`kind`
    'may stand in': the same stages and panels, every band kept, and megamat's stage error on the eight wirings against
    all the flies not higher beyond the wirings' 0.020); with its near-ties (a margin inside twice its standard error).
    None while a part is unread."""
    if guard is None or panels is None or not panels.get('read') or guard.get('cls') is None:
        return dict(cls=None, value=None, near_ties=[], read=False)
    if not all(w in flags for w in ALL_WIRINGS):
        return dict(cls=None, value=None, near_ties=[], read=False)
    bands = not any(is_flag(flags[w]) for w in ALL_WIRINGS)
    stage_worse = list(guard.get('stage_worse') or [])
    near = [f'{s} worse' for s, v in (guard.get('stages') or {}).items()
            if v and v.get('change') is not None and v.get('spread') is not None and v.get('se') is not None
            and abs(float(v['change']) - float(v['spread'])) <= SE_TIMES * float(v['se'])]
    near += [f'panel {x}' for x in panels.get('near_ties') or [] if str(x).endswith(' worse')]
    common = dict(stage_worse=stage_worse, guard_worse=list(guard.get('guard_worse') or []),
                  panels_pay=bool(panels.get('pays')), panels_pay_on=list(panels.get('pays_on') or []),
                  bands_kept=bands, flags={w: flags[w] for w in ALL_WIRINGS if is_flag(flags[w])}, read=True)
    if kind == 'falls':
        if tfall is None or tfall.get('falls') is None:
            return dict(cls=None, value=None, near_ties=[], read=False)
        if tfall.get('near_tie'):
            near.append('the fall on T against half b')
        v = bool(tfall['falls'] and not stage_worse and not panels.get('pays') and bands)
        return dict(common, cls='holds', value=v, t_fall=dict(tfall), near_ties=near)
    st = (guard.get('strength') or {})
    ch, se = st.get('change'), st.get('se')
    if ch is None:
        return dict(cls=None, value=None, near_ties=[], read=False)
    if se is not None and abs(float(ch) - bar_cost) <= SE_TIMES * float(se):
        near.append('megamat on the eight wirings at the cost bar')
    v = bool(float(ch) <= bar_cost and not stage_worse and not panels.get('pays') and bands)
    return dict(common, cls='stands in', value=v, megamat_all8=dict(change=float(ch), se=se), near_ties=near)


def split_reading(rows: Mapping[str, Mapping], base: str) -> dict:
    """(g) at a base (pure): Sb against its base is the claws' part, C against its base the boutons' part; each one's
    mean change of megamat's stage error over the two wirings and both halves and its class; which carries the larger
    change, and whether either moves beyond the bar."""
    out = dict(base=base)
    for arm, part in (('Sb', 'claws'), ('C', 'boutons'), ('S', 'both')):
        r = rows.get(name_of(base, arm)) or {}
        m = r.get('megamat') or {}
        out[part] = dict(arm=arm, change=m.get('mean_change'), falls=r.get('falls'), rises=r.get('rises'),
                         no_class=r.get('no_class'))
    a, b = out['claws']['change'], out['boutons']['change']
    if a is None or b is None:
        out.update(carries=None, beyond_bar=None)
        return out
    out['carries'] = 'claws' if abs(a) > abs(b) else 'boutons' if abs(b) > abs(a) else 'neither'
    out['beyond_bar'] = [p for p in ('claws', 'boutons') if out[p]['falls'] or out[p]['rises']]
    return out


def outcome_letters(identity: str, refused: Sequence[Mapping], rows: Mapping[str, Mapping],
                    gates: Optional[Mapping], finals: Mapping[str, Mapping], apl_flags: Sequence[str]) -> dict:
    """The entry's outcomes (pure): the first of (z), (a), (b), (c) that applies (a letter that waits says so; none may
    apply), the others beside ((d) to (i)). `identity` part I's state; `refused` the refusals recorded; `rows` the
    screen rows; `gates` gates.json; `finals` per final candidate its `eight_class`; `apl_flags` every APL16 read's
    flags. A near-tie turns no letter."""
    names = [name_of(b, a) for b in BASES for a in ARMS]
    beside: Dict[str, dict] = {}
    if identity == 'failed' or refused:
        return dict(first='z', why=("part I failed" if identity == 'failed' else
                                    f"olfsysm refused the spike drive: {[r.get('tag') for r in refused]}"),
                    beside=beside)
    if identity != 'exact':
        return dict(first=None, why=f'part I is {identity}', beside=beside)
    if any(not (rows.get(n) or {}).get('complete') for n in names):
        return dict(first=None, why='waits on the screen: '
                    f"{[n for n in names if not (rows.get(n) or {}).get('complete')]}", beside=beside)
    cls = {n: rows[n] for n in names}
    falls = [n for n in names if cls[n].get('falls') is True]
    rises = [n for n in names if cls[n].get('rises') is True]
    first, why = None, ''
    chosen = list((gates or {}).get('chosen') or []) if gates else None
    falling_final = [n for n in falls if chosen is not None and n in chosen]
    if falls and gates is None:
        first, why = 'waits on the gates', f'{falls} fall; gates.json is not written'
    elif falling_final:
        got = {n: (finals.get(n) or {}) for n in falling_final}
        if any(g.get('value') is True and not g.get('near_ties') for g in got.values()):
            first = 'a'
            why = f"{[n for n, g in got.items() if g.get('value') is True and not g.get('near_ties')]} fall and hold"
        elif any(g.get('value') is None for g in got.values()):
            first, why = 'waits on the gated wave', f'{falling_final} fall; their reads on the eight wirings are open'
    if first is None:
        with_class = [n for n in names if not cls[n].get('no_class')]
        if with_class and not falls and not rises:
            first, why = 'b', "no arm falls or rises at either base: megamat's stage error does not tell the drives apart"
        elif any(n in rises and cls[n]['spike'] for n in names):
            first, why = 'c', f"{[n for n in rises if cls[n]['spike']]} rise"
        else:
            why = why or f'falls {falls}, rises {rises}; none of (a), (b), (c) applies'
    stand = {n: g for n, g in finals.items() if g.get('cls') == 'stands in'}
    beside['d'] = dict(value=bool(any(g.get('value') is True and not g.get('near_ties') for g in stand.values())),
                       finals={n: g.get('value') for n, g in stand.items()})
    pay = [n for n in names if cls[n]['spike'] and (cls[n].get('stage_pays') or cls[n].get('apl16_pays'))]
    beside['e'] = dict(value=bool(pay), arms=pay)
    gain = [n for n in names if cls[n].get('stage_gains')]
    beside['f'] = dict(value=bool(gain), arms=gain, note='a lead (rule 4)')
    beside['g'] = {b: split_reading(cls, b) for b in BASES}
    held = [n for n in names if cls[n].get('no_class')]
    beside['h'] = dict(value=bool(held), arms=held)
    beside['i'] = dict(value=bool(apl_flags), flags=list(apl_flags))
    beside['near_ties'] = {n: cls[n].get('near_ties') for n in names if cls[n].get('near_ties')}
    return dict(first=first, why=why, beside=beside)


CLOSES: Dict[str, str] = {
    'b_or_c': ("With (b) or (c), and not (a): the forms of the APL line that need no olfsysm change are read out. No read "
               "of them follows under the idle-host rule."),
    'd': ("With (d): the note names the KCs' spikes as a drive that megamat's stages and the panels do not reject. It "
          "goes to Tom and Yang as a statement on realism. No base is named."),
    'e_not_d': ("With (e) and not (d): at these factors megamat's stages or the APL16 somata need the family's graded "
                "drive. Whether the calyx fitted again under the spike drive is worth its reads is the next planner's."),
}


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def step0_record(log=print) -> dict:
    """Step 0 from saved runs: each base's megamat stage error and stages on the hemibrain's wiring and M1 against
    each half (E136's reading), its APL16 somata's errors with APL on and off on both (all recordings of each
    condition), and its APL16 bands and APL-effect statistics on both; then a prediction per arm."""
    t0 = time.time()
    names = {b: base_name(b) for b in BASES}
    loaders = {FITTED_NAME: Q.fitted_loader()}
    with registered(loaders) as F:
        mega = megamat_values(F, list(names.values()))
        pv = panel_values_of(F, list(names.values()))
        tags = [f'base:{b}_apl16_{w}' for b in BASES for w in SCREEN_WIRINGS]
        bands = apl16_rows(F, tags, {t: 'saved' for t in tags}, loader=base_loader(F), log=log,
                           cache_name='step0_apl16.csv')
    rec = dict(wirings=list(SCREEN_WIRINGS), halves=dict(HALF_E136), bases={})
    keep = ('rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on', 'rate_rho_off', 'opk_on_tv', 'opk_off_tv',
            'realism_flag', 'max_count_on', 'max_count_off')
    for b, n in names.items():
        m = mega.get(n) or {}
        if any(h not in m for h in HALVES):
            raise FileNotFoundError(f"step 0: {n}'s megamat runs on {SCREEN_WIRINGS} are not all saved")
        apl = {c: {w: float(v) for w, v in (pv.get(n, {}).get(k) or {}).items() if w in SCREEN_WIRINGS}
               for c, k in APL16_KEYS.items()}
        if any(len(apl[c]) != len(SCREEN_WIRINGS) for c in apl):
            raise FileNotFoundError(f"step 0: {n}'s APL16 runs on {SCREEN_WIRINGS} are not all read")
        bd = {}
        for r in bands.to_dict('records') if len(bands) else []:
            if str(r['tag']).startswith(f'base:{b}_'):
                bd[str(r['wiring'])] = {k: (None if isinstance(r.get(k), float) and not np.isfinite(r.get(k))
                                            else r.get(k)) for k in keep + tuple(c for c in r if c.startswith('cal_'))}
        rec['bases'][b] = dict(
            name=n, words=BASE_WORDS[b],
            megamat={h: {w: {k: float(v) for k, v in m[h][w].items() if k in ('stage',) + STAGES}
                         for w in SCREEN_WIRINGS} for h in HALVES},
            megamat_mean={h: {k: float(np.mean([m[h][w][k] for w in SCREEN_WIRINGS])) for k in ('stage',) + STAGES}
                          for h in HALVES},
            apl16=apl, apl16_bands=bd)
    rec['predictions'] = predictions(rec)
    rec['seconds'] = round(time.time() - t0, 1)
    return _js(rec)


PREDICTION_TOLERANCES: Dict[str, float] = {'pn_dendrite': 0.0, 'pn_bouton': 0.05, 'kc_claw': 0.05, 'kc_soma': 0.06,
                                           'stage': 0.03}
PREDICTION_WORDS: Dict[str, str] = {
    'table': ("the entry's row 'each arm, expected': PN dendrites unchanged (APL does not act on them in olfsysm), PN "
              "boutons and KC claws within 0.05 of the base, KC somata within 0.06, megamat's stage error within 0.03"),
    'S': ("neither falls nor rises (megamat's stage error does not tell the drives apart, 2 in 3); may stand in on the "
          "screen; stands in on all eight wirings and the panels 1 in 6; a fall beyond 0.063 that holds 1 in 30"),
    'Sb': "as S: neither falls nor rises; the boutons' input kept, so nearer its base than S",
    'C': "neither falls nor rises; the boutons' part of APL's drive is the smaller one (the calyx's synapse counts)",
    'apl_factor': ("named in advance, not predicted: each read's factor on APL is reported; on older, spike-driven bases "
                   "the spike-only drive needed APL's scales at 1.19 to 1.30 times the base's (E37); here the base is "
                   "driven by the claws' input, whose scale differs from the spike drive's"),
    'apl16': ("on older bases the spike-only refits lost response rate rho on the APL16 panel (0.26 to 0.37 against "
              "0.37 to 0.52); a realism flag on an APL16 read 1 in 2"),
}


def predictions(step0: Mapping) -> dict:
    """A prediction per arm at each base (pure on step 0's bases): per half and wiring, the interval of each stage's
    error and of megamat's stage error ('stage') that the entry's 'each arm, expected' row allows around the base's own
    value, with the words for the classes and the APL factor."""
    out = dict(words=PREDICTION_WORDS, tolerances=PREDICTION_TOLERANCES, arms={})
    for b, rec in (step0.get('bases') or {}).items():
        for a in ARMS:
            iv = {h: {w: {k: [float(v) - PREDICTION_TOLERANCES[k], float(v) + PREDICTION_TOLERANCES[k]]
                          for k, v in rec['megamat'][h][w].items() if k in PREDICTION_TOLERANCES}
                      for w in SCREEN_WIRINGS} for h in HALVES}
            out['arms'][name_of(b, a)] = dict(base=b, arm=a, intervals=iv, classes=PREDICTION_WORDS[a],
                                              expected_class='neither falls nor rises')
    return out


def part_step0(log=print) -> dict:
    """Step 0 (no simulation): `step0_record` written to step0.json and step0_bases.csv (the lock holds the same)."""
    rec = step0_record(log)
    rec.update(time=_now(), host=_host(), **_commits())
    _write_json(out_dir() / 'step0.json', rec)
    rows = []
    for b, r in rec['bases'].items():
        for h in HALVES:
            for w in SCREEN_WIRINGS:
                rows.append(dict(base=b, name=r['name'], half=h, wiring=w, **r['megamat'][h][w]))
    _write_csv(pd.DataFrame(rows), 'step0_bases.csv')
    for b, r in rec['bases'].items():
        log(f"E195 step 0 {b}: megamat's stage error on {'/'.join(SCREEN_WIRINGS)} against half a "
            f"{[round(r['megamat']['a'][w]['stage'], 3) for w in SCREEN_WIRINGS]}, half b "
            f"{[round(r['megamat']['b'][w]['stage'], 3) for w in SCREEN_WIRINGS]}; APL16 somata on "
            f"{[round(v, 3) for v in r['apl16']['on'].values()]}, off {[round(v, 3) for v in r['apl16']['off'].values()]}")
    return rec


# ---------------------------------------------------------------------------
# the score, the gates and the readings beside

SCORE_FILE = 'score.json'


def _times(rt: pd.DataFrame) -> Dict[str, str]:
    return {str(r['tag']): str(r.get('time')) for r in rt.to_dict('records')} if len(rt) else {}


def no_class_of(rt: pd.DataFrame, base: str, arm: str, wirings: Sequence[str] = SCREEN_WIRINGS,
                panels: Sequence[str] = (PANEL, APL16)) -> bool:
    """Whether any of an arm's screen reads ended its hold at a bound (pure on the reads table): "cannot be held"."""
    if not len(rt):
        return False
    tags = {read_tag(base, arm, p, w) for p in panels for w in wirings}
    x = rt[rt['tag'].astype(str).isin(tags)]
    return bool(any(str(v).lower() in ('true', '1', '1.0') for k in ('at_bound_thr', 'at_bound_apl')
                    for v in x.get(k, pd.Series(dtype=object))))


def readings_beside(F, rt: pd.DataFrame, log=print) -> dict:
    """The readings beside, choosing nothing: megamat's co-response at matched response rates (the reads' co_* and the
    bases' runs, E161's `coresponse`); sharing and breadth at each stage (E136's `score_megamat` over every view against
    half b); each read's factors on the threshold and on APL; the boutons' share of APL's inhibition of the claws'
    drive (E191's `bouton_share`); APL's activity by odor in the three windows (score_apl_activity.csv); megamat's stage
    error with aa's entry left out (E184's entries against half b). A reading that cannot be read says why."""
    F0, E161, E183, E184 = M._e136(), M._e161(), M._e183(), M._e184()
    out: Dict[str, object] = {}
    names = [name_of(b, a) for b in BASES for a in ARMS]
    bases = [base_name(b) for b in BASES]
    views = {}
    for n in bases + names:
        try:
            sc = F.score_megamat(n, F0.LOSS_STAGES, HALF_E136['b'], list(SCREEN_WIRINGS), views=None)
            views[n] = None if sc is None else {k: float(v) for k, v in sc.items()
                                               if isinstance(v, (int, float, np.floating)) and np.isfinite(v)}
        except Exception as e:      # a reading beside
            views[n] = f'{type(e).__name__}: {e}'[:300]
    out['all_views_b'] = views
    keep = ('tag', 'base', 'arm', 'panel', 'wiring', 'thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl',
            'bouton_share', 'apl_win_mean_on', 'co_error', 'co_matched_error', 'co_value', 'co_matched_value')
    out['reads'] = rt[[c for c in keep if c in rt.columns]].to_dict('records') if len(rt) else []
    runs = {}
    load_base = base_loader(F)
    for b in BASES:
        for w in SCREEN_WIRINGS:
            r = load_base(f'base:{b}_{PANEL}_{w}')
            if r is not None:
                runs[(f'{b}-base', w)] = r
        for a in ARMS:
            for w in SCREEN_WIRINGS:
                r = load_run(read_tag(b, a, PANEL, w))
                if r is not None:
                    runs[(name_of(b, a), w)] = r
    co, share, aa, act = {}, {}, {}, []
    for (n, w), r in runs.items():
        k = f'{n}_{w}'
        try:
            co[k] = {kk: float(vv) for kk, vv in E161.coresponse(r, E183.CO_READING, w).items()
                     if isinstance(vv, (int, float, np.floating))}
        except Exception as e:
            co[k] = f'{type(e).__name__}: {e}'[:200]
        share[k] = N.bouton_share(r, w)
        try:
            Eb = E184.read_entries({w: r}, 'held', stages=F0.LOSS_STAGES)
            rr = E184.residuals(Eb, Eb.frame[w].to_numpy(dtype=float))
            aa[k] = dict(with_aa=E184.errors_of(Eb, rr)['stage_error'],
                         without_aa=E184.errors_of(Eb, rr, ('aa',))['stage_error'])
        except Exception as e:
            aa[k] = f'{type(e).__name__}: {e}'[:200]
        try:
            a = r.conditions['on']['apl']
            for o, row in a.iterrows():
                act.append(dict(name=n, wiring=w, odor=str(o), **{c: float(row[c]) for c in a.columns}))
        except Exception as e:
            act.append(dict(name=n, wiring=w, error=f'{type(e).__name__}: {e}'[:200]))
    out.update(coresponse=co, bouton_share=share, without_aa_b=aa)
    if act:
        _write_csv(pd.DataFrame(act), 'score_apl_activity.csv')
    return out


def screen_rows(F, rt: pd.DataFrame, log=print) -> Tuple[Dict[str, dict], pd.DataFrame, dict]:
    """Every arm's screen row (`screen_row`) from its reads and its base's saved runs, the APL16 rows of every read and
    base (bands and APL effect), and the values read."""
    names = [name_of(b, a) for b in BASES for a in ARMS]
    bases = [base_name(b) for b in BASES]
    mega = megamat_values(F, bases + names)
    pv = panel_values_of(F, bases + names)
    times = _times(rt)
    tags = [t for t in times if parse_tag(t)[2] == APL16]
    a16 = apl16_rows(F, tags, times, log=log)
    btags = [f'base:{b}_apl16_{w}' for b in BASES for w in ALL_WIRINGS]
    a16b = apl16_rows_bases(F, btags, log)
    flags = {}
    for r in (a16.to_dict('records') if len(a16) else []):
        flags.setdefault(str(r['name']), {})[str(r['wiring'])] = r.get('realism_flag')
    rows = {}
    for b in BASES:
        bn = base_name(b)
        for a in ARMS:
            n = name_of(b, a)
            ch = {h: per_wiring_changes((mega.get(n) or {}).get(h) or {}, (mega.get(bn) or {}).get(h) or {}, 'stage',
                                        SCREEN_WIRINGS) for h in HALVES}
            m = megamat_class(ch)
            sb = {s: per_wiring_changes((mega.get(n) or {}).get('b') or {}, (mega.get(bn) or {}).get('b') or {}, s,
                                        SCREEN_WIRINGS) for s in PAY_STAGES}
            st = stage_class(sb)
            ap = apl16_class({c: (pv.get(n) or {}).get(k) or {} for c, k in APL16_KEYS.items()},
                             {c: (pv.get(bn) or {}).get(k) or {} for c, k in APL16_KEYS.items()})
            bd = bands_class(flags.get(n) or {})
            rows[n] = screen_row(n, m, st, ap, bd, no_class_of(rt, b, a))
    return rows, pd.concat([a16, a16b], ignore_index=True) if len(a16b) else a16, dict(megamat=mega, panels=pv)


def apl16_rows_bases(F, tags: Sequence[str], log=print) -> pd.DataFrame:
    """The bases' saved APL16 runs' bands and APL effect on the eight wirings (`apl16_rows` with their loader)."""
    try:
        return apl16_rows(F, tags, {t: 'saved' for t in tags}, loader=base_loader(F), log=log,
                          cache_name='score_apl16_bases.csv')
    except Exception as e:      # beside: the bases' bands are step 0's on the screen wirings
        log(f'E195 score: the bases\' APL16 rows not read ({type(e).__name__}: {e})'[:300])
        return pd.DataFrame()


def final_records(F, gates: Mapping, rt: pd.DataFrame, a16: pd.DataFrame, rows: Mapping[str, Mapping]
                  ) -> Dict[str, dict]:
    """Per final candidate whose 28 gated reads are done: its class on the eight wirings (`eight_class`): `t_fall` on T
    against half b, E191's `guard_record` against its base on the eight wirings (all the flies), E192's
    `panel_changes` and `panel_classes` on the eight wirings, the bands of its eight APL16 reads."""
    done = set(rt['tag'].astype(str)) if len(rt) else set()
    F0 = M._e136()
    out = {}
    for n in (gates or {}).get('chosen') or []:
        g = ((gates.get('candidates') or {}).get(n) or {})
        if not all(t in done for t in g.get('tags') or []):
            out[n] = dict(cls=None, value=None, near_ties=[], read=False, why='its gated reads are not all done')
            continue
        b, a = n.split('-', 1)
        bn = base_name(b)
        sc_n = F.score_megamat(n, F0.LOSS_STAGES, 'held', list(T_WIRINGS))
        sc_b = F.score_megamat(bn, F0.LOSS_STAGES, 'held', list(T_WIRINGS))
        tf = None
        if sc_n is not None and sc_b is not None:
            tf = t_fall(per_wiring_changes(F.megamat_values(sc_n, F0.LOSS_STAGES, list(T_WIRINGS)),
                                           F.megamat_values(sc_b, F0.LOSS_STAGES, list(T_WIRINGS)), 'stage',
                                           T_WIRINGS))
        guard = N.guard_record(F, n, list(ALL_WIRINGS), None if b == FAMILY else bn)
        pv = panel_values_of(F, [n, bn], ALL_WIRINGS)
        ch = Q.panel_changes(pv[n], pv[bn], list(ALL_WIRINGS))
        fl = {str(r['wiring']): r.get('realism_flag') for r in a16.to_dict('records')
              if str(r.get('name')) == n} if len(a16) else {}
        pc = Q.panel_classes(ch, [str(v) for v in fl.values() if is_flag(v)])
        kind = 'falls' if rows[n].get('falls') else 'may stand in'
        rec = eight_class(kind, tf, guard, pc, fl)
        rec.update(kind=kind, guard=guard, panel_changes=ch, panel_classes=pc)
        out[n] = rec
    return out


def part_score(log=print) -> dict:
    """The score (no simulation): every arm's screen row, the APL16 rows (bands, APL effect, realism flags), the final
    candidates' classes on the eight wirings once read, the outcome letters and the readings beside; score.json,
    score_screen.csv and score_apl16.csv."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    rt = reads_table()
    gates = load_gates() or None
    with registered(all_loaders()) as F:
        rows, a16, vals = screen_rows(F, rt, log)
        finals = final_records(F, gates, rt, a16, rows) if gates else {}
        beside = readings_beside(F, rt, log)
    flags = [f"{r['tag']}: {r['realism_flag']}" for r in (a16.to_dict('records') if len(a16) else [])
             if is_flag(r.get('realism_flag')) and not str(r['tag']).startswith('base:')]
    letters = outcome_letters(identity_state(lock), refusals(), rows, gates, finals, flags)
    choice = gate_choice(rows)
    rec = _js(_str_keys(dict(experiment=EXPERIMENT, time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits(),
                   n_reads=int(len(rt)), identity=identity_state(lock), claws=claws_state(lock),
                   bars=dict(megamat=MEGAMAT_BAR, stand_in=STAND_IN_BAR, stages=STAGE_BARS, apl16=APL16_BARS,
                             panels=PANEL_BARS, se_times=SE_TIMES),
                   rows=rows, gate_choice=choice, gates=gates, finals=finals, letters=letters, closes=CLOSES,
                   realism_flags=flags, values=vals, beside=beside, seconds=round(time.time() - t0, 1))))
    _write_json(out_dir() / SCORE_FILE, rec)
    flat = []
    for n, r in rows.items():
        m = r.get('megamat') or {}
        flat.append(dict(name=n, base=r['base'], arm=r['arm'], complete=r['complete'], no_class=r['no_class'],
                         falls=r.get('falls'), rises=r.get('rises'), mean_change=m.get('mean_change'),
                         stage_pays=r.get('stage_pays'), stage_gains=r.get('stage_gains'),
                         apl16_pays=r.get('apl16_pays'), bands_kept=(r.get('bands') or {}).get('kept'),
                         may_stand_in=r.get('may_stand_in'), near_ties='; '.join(r.get('near_ties') or [])))
    _write_csv(pd.DataFrame(flat), 'score_screen.csv')
    log(f"E195 score: first letter {letters['first']} ({letters['why']}); gate choice "
        f"{(choice or {}).get('chosen')}; {len(flags)} realism flag(s); {rec['seconds']:.0f} s")
    return rec


def part_gates(log=print) -> dict:
    """The gates (no simulation): once every arm's screen is complete, the final candidates (`gate_choice`) written to
    gates.json once, never rewritten, with each one's 28 reads listed in read_list_gated.csv; listed again (no-op for a
    tag already listed) when gates.json exists."""
    lock = require_lock()
    g = load_gates()
    if not g:
        rt = reads_table()
        with registered(all_loaders()) as F:
            rows, _, _ = screen_rows(F, rt, log)
        choice = gate_choice(rows)
        if choice is None:
            log('E195 gates: the screen is not complete; no gate decided')
            return {}
        cands = {n: dict(base=n.split('-', 1)[0], arm=n.split('-', 1)[1],
                         kind='falls' if rows[n].get('falls') else 'may stand in',
                         tags=[r['tag'] for r in gated_rows(*n.split('-', 1))]) for n in choice['chosen']}
        g = _js(dict(choice, candidates=cands, time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits(),
                     rows={n: {k: rows[n].get(k) for k in ('falls', 'rises', 'stage_pays', 'apl16_pays',
                                                            'may_stand_in', 'no_class', 'near_ties')} for n in rows}))
        _write_json(gates_path(), g)
        log(f"E195 gates: {g['why']}")
    rows_g = [r for n in g.get('chosen') or [] for r in gated_rows(*n.split('-', 1))]
    if rows_g:
        rl = append_reads(rows_g)
        check_listed(rl, lock)
        log(f'E195 gates: {len(rows_g)} gated reads listed ({len(rl)} in all)')
    return g


# ---------------------------------------------------------------------------
# the write-up's tables (no simulation)

WRITEUP_STAGES = 'writeup_stages.csv'
WRITEUP_APL16 = 'writeup_apl16.csv'
WRITEUP_HOLDS = 'writeup_holds.csv'
WRITEUP_PREDICTIONS = 'writeup_predictions.csv'
WRITEUP_JSON = 'writeup.json'
STAGE_KEYS: Tuple[str, ...] = ('stage',) + STAGES
WRITEUP_BAND_COLS: Tuple[str, ...] = Q.WRITEUP_BAND_COLS
WRITEUP_EFFECT_COLS: Tuple[str, ...] = Q.WRITEUP_EFFECT_COLS
WRITEUP_READINGS: Dict[str, Tuple[str, ...]] = {'screen': SCREEN_WIRINGS, 'all8': ALL_WIRINGS}


def writeup_base_of(name: str) -> Optional[str]:
    """A read set's base as the score names it ('A1-S' -> 'A1-base', 'F-C' -> 'family'); None for a base's own name."""
    head, _, arm = str(name).partition('-')
    return base_name(head) if head in BASES and arm in ARMS else None


def stage_rows(values: Mapping[str, Mapping[str, Mapping[str, Mapping[str, float]]]], wirings: Sequence[str],
               prefix: str, per_wiring: bool = False) -> pd.DataFrame:
    """Megamat's stage error and each stage's population error (strength by odor), per name and half (pure on
    `megamat_values`' dict, as score.json's values.megamat holds it): rows name, base, reading ('<prefix>_<half>'),
    wiring (each of `wirings` with `per_wiring`, and 'mean', their mean), the levels of STAGE_KEYS and, for a read set,
    the change of each from its base on the same wirings and flies (change_<key>, with se_<key>, the SD over
    sqrt(n), on the 'mean' row). A half whose wirings are not all read is left out."""
    out = []
    for n, halves in values.items():
        b = writeup_base_of(n)
        for h, ws in halves.items():
            if not all(w in ws for w in wirings):
                continue
            bv = ((values.get(b) or {}).get(h) or {}) if b else {}
            has_base = bool(b) and all(w in bv for w in wirings)
            rows = [(w, [w]) for w in wirings] if per_wiring else []
            for w, sel in rows + [('mean', list(wirings))]:
                r = dict(name=n, base=b or '', reading=f'{prefix}_{h}', wiring=w, n=len(sel))
                for k in STAGE_KEYS:
                    r[k] = float(np.mean([float(ws[x][k]) for x in sel]))
                    if has_base:
                        d = per_wiring_changes(ws, bv, k, sel)
                        r[f'change_{k}'] = d['change']
                        if w == 'mean':
                            r[f'se_{k}'] = d['se']
                out.append(r)
    return pd.DataFrame(out)


def final_stage_rows(finals: Mapping[str, Mapping]) -> pd.DataFrame:
    """A final candidate's megamat on the eight wirings against all the flies, as its class read it (pure on
    score.json's finals: E191's guard_record against its base): rows for the base and the candidate, reading 'all8',
    the levels of STAGE_KEYS (strength by odor) and, for the candidate, the change from its base, its standard error as
    E136's compare reads it (at least half the spread) and the spread; and the same over every view (all8_views)."""
    out = []
    for n, f in finals.items():
        g = (f or {}).get('guard') or {}
        if not g.get('strength'):
            continue
        for reading, src in (('all8', dict(stage=g['strength'], **(g.get('stages') or {}))),
                             ('all8_views', dict(g.get('guard') or {}))):
            if not src:
                continue
            base = dict(name=str(g.get('against') or ''), base='', reading=reading, wiring='mean',
                        n=len(g.get('wirings') or []))
            arm = dict(name=n, base=str(g.get('against') or ''), reading=reading, wiring='mean',
                       n=len(g.get('wirings') or []))
            for k in STAGE_KEYS:
                v = src.get(k)
                if not v:
                    continue
                base[k], arm[k] = float(v['ref']), float(v['arm'])
                arm.update({f'change_{k}': float(v['change']), f'se_{k}': float(v['se']),
                            f'spread_{k}': float(v['spread'])})
            out += [base, arm]
    return pd.DataFrame(out).drop_duplicates(['name', 'reading'], keep='first') if out else pd.DataFrame()


def apl16_names(rows: pd.DataFrame) -> pd.DataFrame:
    """score_apl16*.csv's rows with the bases' tags ('base:<base>_apl16_<wiring>') named as the score names the bases
    ('A1-base', 'family'; pure)."""
    if rows is None or not len(rows):
        return pd.DataFrame()
    x = rows.copy()
    is_base = x['tag'].astype(str).str.startswith('base:')
    x.loc[is_base, 'name'] = [base_name(str(t).split(':', 1)[1].rsplit('_', 2)[0]) for t in x.loc[is_base, 'tag']]
    return x


def apl16_summary(rows: pd.DataFrame, readings: Mapping[str, Sequence[str]] = WRITEUP_READINGS) -> pd.DataFrame:
    """The bands and the APL effect of every name's APL16 reads (pure on `apl16_names`' rows; E192's `apl16_summary`
    with the screen's wirings): per name and reading ('screen': the hemibrain's wiring and M1; 'all8': every wiring),
    the number of reads, the mean, least and largest of each of WRITEUP_BAND_COLS and WRITEUP_EFFECT_COLS, and the
    flagged wirings. A reading is given only where all its wirings are read."""
    out = []
    if rows is None or not len(rows):
        return pd.DataFrame()
    for n, g in rows.groupby('name', sort=False):
        for rd, ws in readings.items():
            x = g[g['wiring'].astype(str).isin(ws)]
            if not set(ws) <= set(x['wiring'].astype(str)):
                continue
            r = dict(name=n, base=writeup_base_of(n) or '', reading=rd, n=len(x),
                     wirings=','.join(str(w) for w in x['wiring']))
            for c in WRITEUP_BAND_COLS + WRITEUP_EFFECT_COLS:
                if c in x:
                    v = pd.to_numeric(x[c], errors='coerce')
                    r.update({f'{c}_mean': float(v.mean()), f'{c}_min': float(v.min()), f'{c}_max': float(v.max())})
            fl = {str(w): str(f) for w, f in zip(x['wiring'], x.get('realism_flag', pd.Series(index=x.index)))
                  if is_flag(f)}
            r.update(n_flagged=len(fl), flags=json.dumps(fl))
            out.append(r)
    return pd.DataFrame(out)


def hold_rows(reads: pd.DataFrame, bouton_share: Optional[Mapping[str, float]] = None) -> pd.DataFrame:
    """Each read set's hold per panel (pure on the reads table): the number of reads, the hold's factors on the
    threshold and on APL (each read's against its base's start, whose own factors are 1: part I), on the hemibrain's
    wiring and M1 and their range, whether any ended at a bound, the most simulations a hold took; the share of APL's
    inhibition made at the PN boutons (megamat), with the base's on the same wirings from score.json's
    beside.bouton_share ('<name>_<wiring>', the bases' runs as 'A1-base' and 'F-base'); the response rates held; the
    read's time and memory."""
    bouton_share = dict(bouton_share or {})
    out = []
    if reads is None or not len(reads):
        return pd.DataFrame()
    x = reads.assign(name=[f'{b}-{a}' for b, a in zip(reads['base'], reads['arm'])])
    for (n, p), g in x.groupby(['name', 'panel'], sort=False):
        g = g.sort_values('wiring', key=lambda s: s.map({w: i for i, w in enumerate(ALL_WIRINGS)}))
        r = dict(name=n, base=writeup_base_of(n) or '', panel=p, n=len(g), wirings=','.join(g['wiring'].astype(str)))
        for c in ('thr_factor', 'apl_factor'):
            v = pd.to_numeric(g[c], errors='coerce')
            r.update({f'{c}_min': float(v.min()), f'{c}_max': float(v.max()), f'{c}_mean': float(v.mean())})
            for w in SCREEN_WIRINGS:
                vw = v[g['wiring'].astype(str) == w]
                r[f'{c}_{w}'] = float(vw.iloc[0]) if len(vw) else np.nan
        r['at_bound'] = bool(any(str(v).lower() in ('true', '1', '1.0') for c in ('at_bound_thr', 'at_bound_apl')
                                 for v in g.get(c, pd.Series(dtype=object))))
        r['hold_n_sims_max'] = int(pd.to_numeric(g['hold_n_sims'], errors='coerce').max())
        for c in ('rate_on', 'rate_off', 'bouton_share', 'seconds', 'peak_rss_gb'):
            if c in g:
                v = pd.to_numeric(g[c], errors='coerce')
                r.update({f'{c}_min': float(v.min()), f'{c}_max': float(v.max())})
        if p == PANEL:
            bk = f"{str(n).split('-', 1)[0]}-{BASE_ARM}"       # the readings' key of the base's runs ('F-base')
            mine = [bouton_share.get(f'{n}_{w}') for w in SCREEN_WIRINGS]
            theirs = [bouton_share.get(f'{bk}_{w}') for w in SCREEN_WIRINGS]
            if all(v is not None for v in mine):
                r['bouton_share_screen'] = float(np.mean(mine))
            if theirs and all(v is not None for v in theirs):
                r['base_bouton_share_screen'] = float(np.mean(theirs))
        out.append(r)
    return pd.DataFrame(out)


def prediction_rows(values: Mapping[str, Mapping[str, Mapping[str, Mapping[str, float]]]],
                    tolerances: Mapping[str, float] = PREDICTION_TOLERANCES) -> pd.DataFrame:
    """The lock's prediction per arm against what was read (pure on score.json's values.megamat): per read set, half,
    wiring of the screen and key of the entry's row 'each arm, expected', the change from the base on the same wiring
    and flies, the tolerance and whether the change is inside it."""
    out = []
    for n, halves in values.items():
        b = writeup_base_of(n)
        if not b:
            continue
        for h in HALVES:
            for w in SCREEN_WIRINGS:
                a, bv = ((halves.get(h) or {}).get(w)), (((values.get(b) or {}).get(h) or {}).get(w))
                if a is None or bv is None:
                    continue
                for k, tol in tolerances.items():
                    ch = float(a[k]) - float(bv[k])
                    out.append(dict(name=n, base=b, half=h, wiring=w, key=k, change=ch, tolerance=float(tol),
                                    within=bool(abs(ch) <= float(tol) + 1e-12)))
    return pd.DataFrame(out)


def lane_summary(reads: pd.DataFrame) -> List[dict]:
    """Who read what (pure on the reads table): per lane and wave, the host, the number of reads, the first and last
    read's time, the threads and the queue commits."""
    out = []
    if reads is None or not len(reads):
        return out
    for (lane, wave), g in reads.groupby(['lane', 'wave'], sort=True):
        out.append(dict(lane=str(lane), wave=str(wave), host=str(g['host'].iloc[0]), n=int(len(g)),
                        first=str(g['time'].min()), last=str(g['time'].max()),
                        threads=sorted({int(t) for t in pd.to_numeric(g['threads'], errors='coerce').dropna()}),
                        queue_commits=sorted({str(c) for c in g['queue_commit']})))
    return out


def part_writeup(log=print) -> dict:
    """The write-up's tables (no simulation), from the score of record (score.json, score_apl16*.csv) and the reads:
    the stages on the screen against each half per wiring and their mean, each final candidate and its base on T
    against each half (E136's reading, the only runs this part loads) and on the eight wirings against all the flies
    (the class's reading, from score.json) in writeup_stages.csv; the bands and the APL effect per name on the screen's
    wirings and on all eight in writeup_apl16.csv; the holds in writeup_holds.csv; the lock's prediction per arm
    against what was read in writeup_predictions.csv; the lanes and the score's record in writeup.json."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    score = _read_json(out_dir() / SCORE_FILE)
    if not score:
        raise FileNotFoundError(f'{SCORE_FILE}: no score yet (--part score)')
    rt = reads_table()
    mega = (score.get('values') or {}).get('megamat') or {}
    finals = score.get('finals') or {}
    stages = [stage_rows(mega, SCREEN_WIRINGS, 'screen', per_wiring=True)]
    names_t = [n for n in finals] + [b for b in (writeup_base_of(n) for n in finals) if b]
    if names_t:
        with registered(all_loaders()) as F:
            vt = megamat_values(F, names_t, T_WIRINGS)
        stages.append(stage_rows(vt, T_WIRINGS, 'T'))
    stages.append(final_stage_rows(finals))
    st = pd.concat([s for s in stages if len(s)], ignore_index=True, sort=False)
    _write_csv(st, WRITEUP_STAGES)
    a16 = pd.concat([pd.read_csv(out_dir() / n) for n in (APL16_ROWS, 'score_apl16_bases.csv')
                     if (out_dir() / n).exists()], ignore_index=True, sort=False)
    _write_csv(apl16_summary(apl16_names(a16)), WRITEUP_APL16)
    _write_csv(hold_rows(rt, (score.get('beside') or {}).get('bouton_share')), WRITEUP_HOLDS)
    _write_csv(prediction_rows(mega), WRITEUP_PREDICTIONS)
    rec = _js(dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits(),
                   score=dict(time=score.get('time'), host=score.get('host'), queue_commit=score.get('queue_commit'),
                              queue_dirty=score.get('queue_dirty'), sha256=_sha256_file(out_dir() / SCORE_FILE),
                              n_reads=score.get('n_reads'), first_letter=(score.get('letters') or {}).get('first')),
                   lanes=lane_summary(rt), n_reads=int(len(rt)),
                   seconds_median=float(pd.to_numeric(rt['seconds'], errors='coerce').median()) if len(rt) else None,
                   seconds_max=float(pd.to_numeric(rt['seconds'], errors='coerce').max()) if len(rt) else None,
                   peak_rss_gb_max=float(pd.to_numeric(rt['peak_rss_gb'], errors='coerce').max()) if len(rt) else None,
                   tables=[WRITEUP_STAGES, WRITEUP_APL16, WRITEUP_HOLDS, WRITEUP_PREDICTIONS],
                   seconds=round(time.time() - t0, 1)))
    _write_json(out_dir() / WRITEUP_JSON, rec)
    log(f'E195 writeup: {len(st)} stage rows, {len(rt)} reads; {rec["seconds"]:.0f} s')
    return rec


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_READ_COLUMNS: Tuple[str, ...] = M.VARIANT_READ_COLUMNS


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (E193's `write_variants`): one row per read
    the archive holds (read/<tag>_run.json) with its listed read (wave, base, arm, panel, wiring, gate), its drive
    (pn_claw_to_apl, the boutons' input kept), the hold, the start run, and VARIANT_READ_COLUMNS from the tag's row of
    the reads. A run with no row in the reads or the list is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rl = read_list().set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        base, arm, panel, wiring = parse_tag(tag)
        drive = d.get('drive') or ARM_DRIVES[arm]
        r = dict(tag=tag, variant=tag, base=base, arm=arm, panel=panel, wiring=wiring,
                 **{k: lr[k] for k in ('wave', 'gate')}, start=base,
                 pn_claw_to_apl=drive.get('pn_claw_to_apl'), boutons_to_apl=drive.get('boutons_to_apl'),
                 hold_form=d.get('hold_form'), apl_bracket=json.dumps(d.get('apl_bracket')),
                 start_run=d.get('start_run'), subdir='read', model=d.get('model'), reading=d.get('reading', 'read'),
                 kind_words=(f"{ARM_WORDS[arm]}, at {BASE_WORDS[base]}; on the {panel} input, wiring {wiring}, held at "
                             f"the start run {d.get('start_run')}'s counts"))
        for c in VARIANT_READ_COLUMNS:
            if c in row.index:      # E190's gains' bounds (factor_min, factor_max): no gains here, so no column
                r[c] = row.get(c)
        r.update(host=row.get('host'), lane=row.get('lane'), time=row.get('time'), lock_sha256=row.get('lock_sha256'),
                 queue_commit=row.get('queue_commit'), pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the list: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


# ---------------------------------------------------------------------------
# the lock

DEFINITIONS: Dict[str, str] = {
    'bases': ("F, the unrefitted family, and A1, the fitted model (E136's), each driving APL by the claws' input "
              "(pn_claw_to_apl on) and by the boutons"),
    'arms': ("at each base, with every weight and every other option as the base has them: Sb, the KCs' spikes with "
             "the boutons' input (pn_claw_to_apl off: a KC drives APL only when it spikes, through its KC->APL "
             "weights); S, the KCs' spikes alone (Sb with the bouton->APL scale at 0, E37's form); C, the claws' input "
             "alone (the base's drive with the bouton->APL scale at 0)"),
    'drive': ("set on the built model's olfsysm parameters before any of its simulations (mp.kc.pn_claw_to_apl); the "
              "bouton->APL scale (wPNAPL_scale) in the read's parameters, at 0 for S and C; E10's base_kws is the "
              "record of the spike drive's settings (pn_claw_to_apl False; spikes_only by the scale, a parameter)"),
    'hold': ("E139's, as E191's hold_and_run_arm uses it (E191's `hold`, E161's hold_arm form: the threshold with APL "
             "off, then one factor on APL->KC, KC->APL and bouton->APL with APL on), with E136's wider range for the "
             "tied APL factor (0.01 to 10); every read holds its base's two response counts on its own panel; a hold "
             "that ends at a bound: 'cannot be held', named, with no class"),
    'paths': ("megamat: E171's start of the base and E183's build_with (E191's build_context under one APL); the APL16 "
              "input and the other panels: E184's panel path (E191's build_panel) from E171's start of F, and at the "
              "fitted model from E192's fitted_panel_start (E136's saved A1 run on the panel and wiring)"),
    'wirings': ("Tom, 2026-12-20 10:11: the screen reads the hemibrain's wiring (real) and M1, the map wirings of E184 "
                "and E190; the other six only for a final candidate"),
    'flies': ("nothing is fitted, so each megamat read is scored against half a and against half b (E136's halves, "
              "strength by odor); each APL16 read against all recordings of its condition: 11 of control flies, 8 with "
              "APL output blocked (TNT)"),
    'bars': ("megamat's stage error 0.063 (Tom, 2026-12-20 10:40); the stages' and the panels' own spreads stay the "
             "wirings': PN boutons 0.015, KC claws 0.017, KC somata 0.057; validation2 0.038, control mixtures 0.027, "
             "APL16 somata 0.051 with APL on and 0.090 with APL off; 'stands in' uses the wirings' 0.020 on the cost "
             "side. Where a reused class holds 0.020 for megamat's fall (E136's classify in E191's guard_record), this "
             "script reads that clause itself at 0.063 and takes the stages' and the panels' clauses unchanged"),
    'budget': '84 reads at most, with part I\'s 4',
    'gate': 'strength by odor alone; nothing is chosen, no base is named, and no class of record changes',
}
CLASSES: Dict[str, str] = {
    'falls': "megamat's stage error lower than the arm's base's by more than 0.063 on both wirings against both halves",
    'rises': 'higher by more than 0.063, likewise',
    'a_stage_pays': ("the error of the PN boutons, the KC claws or the KC somata higher beyond that stage's spread on "
                     "both wirings against half b"),
    'a_stage_gains': 'lower likewise, with no stage paying; a lead (rule 4)',
    'the_apl16_somata_pay': 'their error higher beyond 0.051 with APL on, or beyond 0.090 with APL off, on both wirings',
    'may_stand_in': ("the screen: S or Sb neither falls nor rises, no stage pays, the APL16 somata do not pay, and all "
                     "four bands are kept on both wirings"),
    'holds': ("a final candidate that falls (rule 3): on T against half b megamat's stage error lower by more than "
              "0.063 and twice its standard error; on the eight wirings no megamat stage (E191's guard_record, E139's "
              "stages' clause) and no held-out panel (E192's panel_classes) worse beyond its own spread, and every "
              "band kept"),
    'stands_in': ("a final candidate that may stand in: on the eight wirings no megamat stage and no held-out panel "
                  "worse beyond its own spread, megamat's stage error (the eight wirings against all the flies) not "
                  "higher beyond the wirings' 0.020, and every band kept; no fall is claimed"),
    'cannot_be_held': 'the hold does not reach both response counts inside its range; named, with no class',
    'near_tie': ("a class on which the two wirings or the two halves disagree, or, on the eight wirings, whose margin "
                 "is inside twice its standard error; named, it turns no letter"),
    'change': "from the arm's base on the same wiring and the same flies",
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c) that applies; the others beside',
    'z': "An identity fails, or olfsysm refuses the spike drive with a base's options (1 in 10). It stops.",
    'a': 'An arm falls and holds (1 in 30). It goes to Tom and Yang with its panels. No base is named.',
    'b': "Megamat's stage error does not tell the drives apart (2 in 3): no arm falls or rises at either base.",
    'c': "An arm with the KCs' spikes rises at a base (1 in 5).",
    'd': "The KCs' spikes stand in (1 in 6).",
    'e': 'A stage or the APL16 somata pay for the spikes (1 in 2).',
    'f': 'A stage gains (1 in 5). A lead.',
    'g': ("The split. Sb against its base is the claws' part and C against its base the boutons' part: which of the "
          "two carries a change."),
    'h': 'An arm cannot be held (1 in 6).',
    'i': 'A realism flag on an APL16 read (1 in 2).',
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read, with any flag posted as 'Realism flag:'.",
    "Megamat's response rate is held at each base's 0.0915 (the flies' 0.0915).",
    "The arms are the side that is easier to defend. What this entry names as hard to defend is the family's own "
    "drive: a graded claw input to APL, and a boutons' input that the calyx's synapse counts make the smaller one.",
    "What stays hard to defend in every arm: about 0.71 of APL's inhibition at the PN boutons, against the connectome's "
    "0.105, and the range of the breadth weighting.",
    "Named in advance: each read's factor on APL. On older bases the spike-only drive needed APL's scales at 1.19 to "
    "1.30 times the base's (E37).",
    "Concentrations: megamat is at 10^-3 on both sides, and no megamat number involves paa, euc or -aPine. Every APL16 "
    "read does: their model input is the ORN data within 1 log10 unit of the flies' concentrations. That touches the "
    "bands, the APL-effect statistics and the classes on the APL16 somata.",
)
STATEMENTS: Tuple[str, ...] = (
    "A read: `hold_and_run_drive`: the base's start (E171's start_of; E192's fitted_panel_start at the fitted model off "
    "megamat), E191's build_context under one APL with the base's four unscaled weights (E183's base_weights), the drive "
    "set (`set_drive`: mp.kc.pn_claw_to_apl), the bouton->APL scale (`arm_params`), E191's hold with E136's wider "
    "range, E134's run_stages, which must give the hold's outputs exactly, and the drive checked after the runs "
    "(`check_drive`). No file of E191, E184, E192, E189, E136 or E10 is changed.",
    "Part I (keyed by this lock's sha256, identity_real.json): 'Fmegamat', 'A1megamat', 'Fapl16', 'A1apl16', each "
    "base's own drive through the read path on the hemibrain's wiring against its saved run (E171's start; E192's "
    "fitted_panel_start for A1 on the APL16 input), exact with 0 differing spike counts and responses with APL on and "
    "off; beside, 'claws' (`claws_check_one`). Every read waits on the four; a read under the spike drive on the claws "
    "check too.",
    "The claws: E90's subtractive reader (E134's default) for every read; under the spike drive only once the claws "
    "check is exact. olfsysm forms each claw's drive from the boutons and APL's activity at the step before whatever "
    "drives APL, so the reader is the same; the check shows it on two odors. E191's claws_check runs in L0's units, "
    "whose builder (kcq.apl_units) refuses pn_claw_to_apl off, so the check is E191's form under one APL.",
    "(z): a failed identity, or a read under the spike drive that olfsysm or pyolfsysm refuses (refusals/<tag>.json, "
    "written before the error stops the lane). No olfsysm change is made for it.",
    "The read list holds the lock's 24 planned reads (wave M, then wave A) and, once gates.json is written, the final "
    "candidates' 28 reads each in read_list_gated.csv; nothing is listed past the cap (80 listed, 84 with part I) or a "
    "wave's budget.",
    "The score reads every name through E136's registered variants under E139's measure (strength by odor): the arms' "
    "reads; the family as E136's 'family'; the fitted model as E192's 'A1-base' (fitted_loader).",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='claws', point="'the claws' reader under the spike drive is checked against olfsysm's own claws on two odors "
                           "(E191's claws_check)'; 'if E90's reader does not return the run's own claws ..., the claws "
                           "are taken from olfsysm's saved claw states'",
         chosen=("E191's claws_check form under one APL (`claws_check_one`: the family on real, eb and 1-8ol, S and Sb, "
                 "E90's claw_inputs against olfsysm's claw_sims at every step after the first, to 1e-9 of the largest); "
                 "the fallback, a build that saves olfsysm's claw states for every read, is written only if the check "
                 "fails, by amendment; until then a spike-drive read waits"),
         why=("E191's claws_check builds L0's 529 units, which kcq.apl_units refuses with pn_claw_to_apl off; olfsysm "
              "forms the claws the same way under either drive")),
    dict(id='hold_bracket', point="'with E136's wider range for the tied APL factor'",
         chosen=("every read, part I's included, through E191's hold with gain=True: E139's form with the tied APL "
                 "factor's bracket 0.01 to 10 (E191's GAIN_APL_BRACKET); the threshold's 0.1 to 10"),
         why="the spike drive changes the units of APL's drive, so the factor may move far from 1"),
    dict(id='build_params', point="the build of an arm whose bouton->APL scale is 0",
         chosen=("built at the base's own start parameters (the initial simulation the base's, which the simulator "
                 "checks), then the drive set and the hold from the arm's parameters (bouton->APL at 0 for S and C)"),
         why="the build is then the base's, and only the drive and the scale differ"),
    dict(id='gate_order', point="'An arm that falls goes first. Then an arm that may stand in: S before Sb, the fitted "
                                "model before the family'",
         chosen=("falling arms first, the largest mean fall over the two wirings and both halves first (ties in the "
                 "entry's order: S, Sb, C; the fitted model first), then arms that may stand in in the entry's order; "
                 "at most two; decided once the six screen rows are complete; an arm with a near-tie on its class is "
                 "not of that class"),
         why='the entry orders the kinds; within a kind the larger fall is the more informative read'),
    dict(id='no_class', point="'Cannot be held ... It is named and has no class'",
         chosen="an arm with any of its four screen reads at a bound has no screen class; it is named under (h)",
         why='a class read from part of an arm would mix held and unheld reads'),
    dict(id='eight_wirings', point="'on the eight wirings no megamat stage ... is worse beyond its own spread'",
         chosen=("E191's guard_record against the arm's base on the eight wirings against all the flies (E139's "
                 "classify: its stages' clause, stage_worse; its views' guard beside); its megamat fall clause (0.020) "
                 "is not read; 'holds' reads megamat's fall on T against half b at 0.063 and twice its standard error; "
                 "'stands in' reads megamat's change on the eight wirings against all the flies at 0.020"),
         why="the entry's bar for a fall is 0.063; the stages' and the panels' clauses stay the reused ones"),
    dict(id='letters_wait', point="the first of (z), (a), (b), (c)",
         chosen=("no first letter while part I is not exact or a screen row is not complete; with an arm that falls, "
                 "(a) waits on the gates and the gated reads; with none of the four applying, no first letter, and the "
                 "falls and rises are named"),
         why='a letter is read only on complete classes'),
    dict(id='readings_beside', point="the readings beside, choosing nothing",
         chosen=("co-response at megamat's somata (E161's coresponse, of record and at matched response rates); every "
                 "view of each megamat stage against half b; the hold's factors; E191's bouton_share; APL's window "
                 "means by odor (score_apl_activity.csv); megamat's stage error with aa's entries left out (E184's "
                 "entries against half b)"),
         why="the entry's list, each from the saved runs"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E195's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E195\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E195')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def lock_contents(step0: Optional[Mapping] = None) -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the bases, arms and
    drives, the wirings, halves, hold and bars, the waves with their budgets and planned reads, part I, step 0 (each
    base's saved values on the screen's wirings and the predictions), the classes, the outcomes, realism, STATEMENTS and
    OPEN_POINTS, with the other experiments' locks' sha256."""
    from experiments import E10_joint_fit as J
    from experiments import E161_kc_specific_gains as E161
    from experiments import E171_oracle_coresponders_stages as E171
    E184 = M._e184()
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    planned = planned_rows()
    s0 = step0_record() if step0 is None else step0
    spike_kws = J.base_kws(None, 'spikes')
    claw_kws = J.base_kws(None, 'claws')
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        bases={b: dict(words=BASE_WORDS[b], name=base_name(b), start=b, apl_exp=E171.BASES[b].apl_exp)
               for b in BASES},
        arms={a: dict(words=ARM_WORDS[a], **ARM_DRIVES[a]) for a in (BASE_ARM,) + ARMS},
        spike_drive_record=dict(source="E10's base_kws(None, 'spikes')",
                                differs_from_claws={k: [claw_kws.get(k), spike_kws.get(k)]
                                                    for k in sorted(set(spike_kws) | set(claw_kws))
                                                    if str(claw_kws.get(k)) != str(spike_kws.get(k))},
                                bouton_scale=BOUTON_SCALE),
        wirings=dict(screen=list(SCREEN_WIRINGS), other=list(OTHER_WIRINGS), S=list(S_WIRINGS), T=list(T_WIRINGS),
                     identity=IDENTITY_WIRING),
        halves=dict(HALF_E136), panel=PANEL, panels=list(PANELS),
        hold=dict(dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF),
                  apl_bracket=list(N.GAIN_APL_BRACKET),
                  apl_bracket_e139=list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket']),
                  targets="the start run's own two response counts (E161's family_counts)"),
        bars=dict(megamat=MEGAMAT_BAR, stand_in=STAND_IN_BAR, se_times=SE_TIMES, stages=STAGE_BARS,
                  pay_stages=list(PAY_STAGES), apl16=APL16_BARS, panels=PANEL_BARS,
                  megamat_ruling="Tom, 2026-12-20 10:40: megamat's bar is 0.063, the model flies' spread"),
        waves=WAVES, budget=BUDGET, read_cap=READ_CAP, n_identity_reads=N_IDENTITY_READS, gate_max=GATE_MAX,
        gate_reads=GATE_READS,
        reads=dict(planned=[{k: r[k] for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in ('M', 'A')},
                   gated_form=[{k: r[k] for k in ('panel', 'wiring')} for r in gated_rows(FITTED, 'S')]),
        identities=dict(wiring=IDENTITY_WIRING, which=list(IDENTITIES), claws_check=CLAWS_CHECK,
                        claws_odors=list(CLAWS_ODORS), rows={k: r['tag'] for k, r in identity_rows().items()},
                        criterion="0 differing spike counts and responses with APL on and off (the entry's)"),
        step0=s0, classes=CLASSES, outcomes=OUTCOMES, closes=CLOSES, realism=list(REALISM),
        statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        values_of_record=dict(flies_T_b=0.856, family_T_b=M.FAMILY_T_B, fitted_model_T_b=M.FITTED_MODEL,
                              bouton_share_family=0.71, bouton_share_synapses=0.105,
                              e37_spike_only_apl_scales=[1.19, 1.30], megamat_rate=0.0915),
        locks=dict(e191=_sha256_file(N.LOCK_COPY), e192=_sha256_file(Q.LOCK_COPY), e190=_sha256_file(M.LOCK_COPY),
                   e184=_sha256_file(E184.LOCK_COPY), e171=_sha256_file(E171.LOCK_COPY),
                   e161=_sha256_file(E161.LOCK_PATH)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E195_lock.json and results/.../lock.json with the same
    bytes, step 0's files beside; commit the first before any read. Once reads exist, a new lock may change only
    VOLATILE entries and the commits."""
    s0 = part_step0()
    rec = lock_contents({k: v for k, v in s0.items() if k not in ('time', 'host') and not k.endswith(('_commit',
                                                                                                        '_dirty'))})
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
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E195_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's `amended_from`).
    PermissionError otherwise. Its sha256 in 'sha256', the shared copy's in 'results_sha256'."""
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
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json, refused unless committed and the shared copy is the same or
    the lock before it (E193's `copy_lock`)."""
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
            raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended: not copied')
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(mine)
    os.replace(tmp, lock_path())
    return _sha256_file(lock_path())


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'copy-lock', 'step0', 'identity', 'plan', 'list', 'read', 'score', 'gates',
                             'variants', 'writeup'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES) + [CLAWS_CHECK],
                    choices=list(IDENTITIES) + [CLAWS_CHECK],
                    help="--part identity: which (part I's four and the claws check by default)")
    ap.add_argument('--waves', nargs='*', default=None, help='--part read: only these waves')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0()
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') or (rec.get(k) or {}).get('error') for k in bad]}")
    elif a.part == 'plan':
        part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'score':
        part_score()
    elif a.part == 'gates':
        part_gates()
    elif a.part == 'variants':
        print(f'E195 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        part_writeup()
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves)


if __name__ == '__main__':
    main()

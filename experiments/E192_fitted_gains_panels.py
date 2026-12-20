#!/usr/bin/env python3
"""E192, the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along the breadth
weighting (experiment_priorities.md E192; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20
01:10; moved in by viki 2026-12-20 01:28 under the idle-host rule, inside the line of Tom's ruling of 2026-12-14 11:20;
the planner's full text in the shared directory's notes/E192_idle_host_planner.md). Reads at fixed values named
beforehand: no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain.

Part P reads E190's two megamat-only points, J (the joint point, E190f-joint-s3-free-x0p5, 180 gains at five sites) and
B (the APL->bouton point, E190f-aplbouton-s2-free-x0p5, 36 gains), by the sha256 of their saved profile files, on the
held-out panels (validation2, the mixtures, the APL16 input with APL on and off): at the unrefitted family on the eight
wirings (P1); at the fitted model (E136's A1) on megamat on S and on the panels on the eight wirings (P2); two of E190's
label draws of each point at validation2 and the APL16 input on T (P3). Every read goes through E190's `run_read`
(`point_weights`, `hold_and_run`, which is E184's `hold_and_run_panel` off megamat), unchanged: each read holds its
base's two response counts on that panel.

Part D reads the gain at the claws (olfsysm's `apl_inh_divisive`, E191's D-c) beside linear APL ('base') along the
breadth weighting (E170's exponent k: E161's `weighted` of the counted APL->KC weights at k): at the family with k at 1
and at 0.5 (D1); at the fitted model with k at 0 (D2), both through E191's `hold_and_run_arm` (its start E171's); at the
fitted model's calyx at the additive term 3141 (E174's cell BK_a3141_g1, the rule's PN gain) with k at 2 and at 0 (D3),
built as E174 reads that cell (E136's A1 kwargs at the cell's coordinates) and held through E191's `hold` from E174's
saved megamat read of the cell (`hold_and_run_cell`).

Not as written (see the lock's 'stopped'): P2's 48 panel reads at the fitted model. E184's `hold_and_run_panel` takes
its start from E171's `start_of`, whose base A1 starts on megamat only (E171's BASES['A1'].panels), so the fitted model
has no panel path through E184's, though E136's saved A1 panel runs are on hand. They are not listed; viki takes them
to a planner.

Waves (the entry's Design): step 0 (no simulation, `part_step0`); part I (`part_identity`, five reads on P3: the
family's saved validation2, mixtures and APL16 runs through the new path, J against E190's saved megamat read, E174's
cell at 3141 against E174's saved megamat read, each with 0 differing counts); P1, P2, P3 (136 planned, 88 listed); D1,
D2, D3 (40); the gated reads of part D (at most 80: S's wirings for at most four arms with their bases, then the panels
for at most two, `part_gates`); the score (`part_score`). The cap: 261 with part I's five.

Parts (CLI `--part`): lock; step0; identity [--which ...]; plan; list; read --lane <host>-<n> [--reverse]
[--max-rss-gb G] [--waves ...]; score; gates; variants.

Outputs: results/E192_fitted_gains_panels/ (lock.json, read_list.csv, read_list_gated.csv, identity_P3.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, entries/, step0*.{json,csv}, score*.{json,csv},
gates.json); runs in outputs/E192_fitted_gains_panels/read/ and the archive's data/model_outputs/E192.../read/ (E134's
step-3 layout, with <tag>_factors.parquet and <tag>_boutons.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part step0     # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part identity
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part read --lane <host>-<n> [--reverse] \\
        [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part score     # no simulation
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import re
import sys
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from kcq import harness as H

EXPERIMENT = 'E192_fitted_gains_panels'
SCRIPT = 'experiments/E192_fitted_gains_panels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E192_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20 01:10'
CANONICAL_NAME = ('the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along the '
                  'breadth weighting')
ENTRY = ("experiment_priorities.md item E192 (planned by " + PLANNER + "; moved in by viki 2026-12-20 01:28 under the "
         "idle-host rule, inside the line of Tom's ruling of 2026-12-14 11:20; verbatim in "
         "notes/E192_idle_host_planner.md, section 3)")
SPEC_NOTE = 'notes/E192_idle_host_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
APL16 = 'apl16'
# the held-out panels in the entry's order of reading (the APL16 input first within each step)
PANELS: Tuple[str, ...] = (APL16, 'validation2', 'mixtures')
DRAW_PANELS: Tuple[str, ...] = (APL16, 'validation2')
IDENTITY_WIRING = 'P3'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
BAR = M.BAR
SE_TIMES = M.SE_TIMES
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS

# ---------------------------------------------------------------------------
# part P: the points, their draws and the bases

POINTS: Dict[str, str] = {'J': 'E190f-joint-s3-free-x0p5', 'B': 'E190f-aplbouton-s2-free-x0p5'}
POINT_CELLS: Dict[str, str] = {'J': 'joint', 'B': 'aplbouton'}
POINT_WORDS: Dict[str, str] = {
    'J': "J, E190's joint point (180 gains by glomerulus at five sites; its fit's point of record, the free candidate "
         "at step 3, x0.5)",
    'B': "B, E190's APL->bouton point (36 gains by glomerulus; its fit's point of record, the free candidate at step 2, "
         "x0.5)",
}
# E190's label draws d1 and d2 of each point (E190's gates.json 5_choice)
DRAWS: Dict[str, Tuple[str, str]] = {
    'Jd1': ('J', 'E190l-joint-s3-free-x0p5-d1'), 'Jd2': ('J', 'E190l-joint-s3-free-x0p5-d2'),
    'Bd1': ('B', 'E190l-aplbouton-s2-free-x0p5-d1'), 'Bd2': ('B', 'E190l-aplbouton-s2-free-x0p5-d2'),
}
LABELS: Dict[str, str] = dict(POINTS, **{k: v[1] for k, v in DRAWS.items()})
# the bases: the unrefitted family and the fitted model (E190's contexts; E171's starts)
FAMILY, FITTED = 'F', 'A1'
P_BASES: Tuple[str, ...] = (FAMILY, FITTED)
BASE_WORDS: Dict[str, str] = {FAMILY: M.CONTEXT_WORDS['F'], FITTED: M.CONTEXT_WORDS['A1']}

# ---------------------------------------------------------------------------
# part D: the contexts along the breadth weighting and the arms

LINEAR = N.LINEAR                    # 'base': linear APL
GAIN_ARM = 'D-c'                     # E191's gain at the claws (olfsysm's apl_inh_divisive, E92's 'div' form)
D_ARMS: Tuple[str, ...] = (LINEAR, GAIN_ARM)
CELL = 'BK_a3141_g1'                 # E174's cell: the fitted model's calyx at the additive term 3141, the rule's gain
CELL_START = 'C3141'
# context -> (its start: E171's base or E174's cell, the breadth exponent k, its wave)
D_CONTEXTS: Dict[str, dict] = {
    'Fk1': dict(start=FAMILY, exponent=1.0, wave='D1'),
    'Fk0p5': dict(start=FAMILY, exponent=0.5, wave='D1'),
    'A1k0': dict(start=FITTED, exponent=0.0, wave='D2'),
    'C3141k2': dict(start=CELL_START, exponent=2.0, wave='D3'),
    'C3141k0': dict(start=CELL_START, exponent=0.0, wave='D3'),
}
D_CONTEXT_WORDS: Dict[str, str] = {
    'Fk1': "the unrefitted family with APL's breadth weighting at exponent 1 (the family's 2)",
    'Fk0p5': "the unrefitted family with APL's breadth weighting at exponent 0.5",
    'A1k0': "the fitted model (E136's A1, E171's start) without APL's breadth weighting (exponent 0)",
    'C3141k2': ("the fitted model's calyx at the PN normalization's additive term 3141 and the rule's PN gain (E174's "
                "cell BK_a3141_g1), APL's breadth weighting at the family's exponent 2"),
    'C3141k0': "E174's cell BK_a3141_g1 without APL's breadth weighting (exponent 0)",
}
ARM_WORDS: Dict[str, str] = {LINEAR: 'linear APL', GAIN_ARM: N.MAP_WORDS['D'] + ', at the claws'}
FAMILY_EXP = 2.0

# ---------------------------------------------------------------------------
# the waves and their budgets (the entry's Design); part I's five beside

WAVES: Dict[str, dict] = {
    'P1': dict(words='J and B at the family: three panels on eight wirings', budget=48),
    'P2': dict(words='J and B at the fitted model: megamat on S, three panels on eight wirings', budget=56),
    'P3': dict(words='draws d1 and d2 of each point at validation2 and the APL16 input, on T', budget=32),
    'D1': dict(words='the family at exponents 1 and 0.5, linear and with the gain, on T', budget=16),
    'D2': dict(words='the fitted model at exponent 0, linear and with the gain, on T', budget=8),
    'D3': dict(words="the fitted model's calyx at 3141, exponents 2 and 0, linear and with the gain, on T", budget=16),
    'gated': dict(words="part D: S's wirings for at most four arms with their bases (32); the panels for at most two "
                        "(48)", budget=80),
}
N_IDENTITY_READS = 5
BUDGET = 261
READ_CAP = BUDGET - N_IDENTITY_READS
GATE_BUDGETS: Dict[str, int] = {'other_wirings': 32, 'panels': 48}
GATE_MAX_ARMS: Dict[str, int] = {'other_wirings': 4, 'panels': 2}
GATED = 'gated'
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'kind', 'point', 'base', 'context', 'label', 'arm', 'panel',
                                 'wiring', 'profiles', 'listed', 'listed_host', 'listed_commit', 'gate')
# planned rows that are not listed, and why (the entry cannot be implemented as written there)
STOPPED: Dict[str, str] = {
    'P2_panels': ("P2's panel reads at the fitted model (48: J and B on validation2, the mixtures and the APL16 input "
                  "on the eight wirings). The entry's hold is E184's panel path, whose start is E171's start_of; E171's "
                  "base A1 starts on megamat only (BASES['A1'].panels == ('megamat',); its source reads megamat's runs "
                  "whatever the panel), so E184's hold_and_run_panel refuses A1 on every held-out panel. E136's saved "
                  "A1 panel runs (A1_<panel>_<wiring>, the eight wirings, the three panels) are on hand. Not listed; "
                  "a planner names the path (e.g. E184's steps from E136's saved A1 panel runs) by amendment."),
}

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E192_fitted_gains_panels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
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


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb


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
# names

def read_tag(context: str, label: str, panel: str, wiring: str) -> str:
    """'<context>-<label>_<panel>_<wiring>': part P E190's form ('F-E190f-joint-s3-free-x0p5_apl16_P3'), part D E191's
    ('Fk1-D-c_megamat_P3', 'C3141k0-base_megamat_M2')."""
    if context in P_BASES:
        if label not in LABELS.values():
            raise ValueError(f'{label=}: not a point or draw of part P')
    elif context in D_CONTEXTS:
        if label not in D_ARMS:
            raise ValueError(f'{label=}: not an arm of part D')
    else:
        raise ValueError(f'{context=}')
    if panel not in (PANEL,) + PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}')
    return f'{context}-{label}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(context, label, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    context, label = head.split('-', 1)
    if read_tag(context, label, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return context, label, panel, wiring


def point_key(label: str) -> str:
    """'J', 'B', 'Jd1', ... of an E190 label."""
    for k, v in LABELS.items():
        if v == label:
            return k
    raise ValueError(f'{label=}')


# ---------------------------------------------------------------------------
# the profiles (E190's files, by their sha256)

def e190_profiles(label: str) -> Dict[str, Tuple[str, str]]:
    """A point's or draw's profiles as E190's read list holds them ({site: (file name, sha256)}), the same in every
    listed read of the label, each file's sha256 checked on hand (RuntimeError otherwise)."""
    rl = M.read_list()
    hit = rl[rl['label'].astype(str) == label] if len(rl) else rl
    if not len(hit):
        raise RuntimeError(f"{label} is not in E190's read list")
    got = {json.dumps(json.loads(str(p) or '{}'), sort_keys=True) for p in hit['profiles']}
    if len(got) != 1:
        raise RuntimeError(f"{label}: E190's read list holds it with {len(got)} sets of profiles")
    prof = {s: (str(v[0]), str(v[1])) for s, v in json.loads(next(iter(got))).items()}
    if not prof:
        raise RuntimeError(f'{label}: no profile file')
    for s, (nm, sha) in prof.items():
        p = M.profiles_dir() / f'{nm}.csv'
        if not p.exists() or _sha256_file(p) != sha:
            raise RuntimeError(f"E190's profiles/{nm}.csv is not its read list's (sha256 {sha[:8]}...)")
    return prof


def profiles_json(prof: Mapping[str, Sequence[str]]) -> str:
    """E190's read list's 'profiles' text of a label's profiles (E190's `profiles_json`: SITES' order)."""
    return M.profiles_json({s: tuple(v) for s, v in prof.items()})


def profiles_record() -> Dict[str, dict]:
    """The lock's record of part P's labels: per key (J, B, Jd1, ...) its E190 label, cell, profiles (site -> [file,
    sha256]), and, for a draw, its point and E190's seed and correlation (gates.json 5_choice)."""
    gates = _read_json(M.gates_path())
    chosen = {c['label']: c for c in (gates.get('5_choice') or {}).get('chosen') or []}
    out = {}
    for k, lab in LABELS.items():
        point = k if k in POINTS else DRAWS[k][0]
        rec = dict(label=lab, point=point, cell=POINT_CELLS[point],
                   profiles={s: list(v) for s, v in e190_profiles(lab).items()})
        if k in DRAWS:
            c = chosen.get(POINTS[point])
            d = next((x for x in (c or {}).get('draws') or [] if x['label'] == lab), None)
            if d is None:
                raise RuntimeError(f"{lab}: not one of E190's draws of {POINTS[point]} (gates.json 5_choice)")
            rec.update(seed=int(d['seed']), r=float(d['r']))
        out[k] = rec
    return out


# ---------------------------------------------------------------------------
# the planned reads

def _row(wave: str, kind: str, point: str, base: str, context: str, label: str, panel: str, wiring: str,
         profiles: str = '', arm: str = '') -> dict:
    return dict(tag=read_tag(context, label, panel, wiring), wave=wave, kind=kind, point=point, base=base,
                context=context, label=label, arm=arm, panel=panel, wiring=wiring, profiles=profiles)


def planned_rows(profiles: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """Every planned read of parts P and D (no gated read), in the entry's order with the APL16 input first within each
    step, each with 'stopped' (the key of STOPPED, or ''): P1 (the panels, the points, the eight wirings); P2 (megamat on
    S, then the panels on the eight wirings, stopped); P3 (the two panels, the four draws, T); D1, D2, D3 (the contexts,
    linear then the gain, T). 176 reads, 128 of them not stopped. `profiles` (key -> record with 'profiles', the lock's
    `profiles_record`) gives part P's files; E190's read list by default."""
    prof = profiles_record() if profiles is None else profiles
    pj = {k: profiles_json(prof[k]['profiles']) for k in LABELS}
    rows: List[dict] = []
    for panel in PANELS:
        for p in POINTS:
            rows += [_row('P1', 'point', p, FAMILY, FAMILY, POINTS[p], panel, w, pj[p]) for w in ALL_WIRINGS]
    for p in POINTS:
        rows += [_row('P2', 'point', p, FITTED, FITTED, POINTS[p], PANEL, w, pj[p]) for w in S_WIRINGS]
    for panel in PANELS:
        for p in POINTS:
            rows += [dict(_row('P2', 'point', p, FITTED, FITTED, POINTS[p], panel, w, pj[p]), stopped='P2_panels')
                     for w in ALL_WIRINGS]
    for panel in DRAW_PANELS:
        for d, (p, lab) in DRAWS.items():
            rows += [_row('P3', 'draw', d, FAMILY, FAMILY, lab, panel, w, pj[d]) for w in T_WIRINGS]
    for ctx, c in D_CONTEXTS.items():
        for arm in D_ARMS:
            rows += [_row(c['wave'], 'arm', ctx, c['start'], ctx, arm, PANEL, w, arm=arm) for w in T_WIRINGS]
    order = {w: i for i, w in enumerate(WAVES)}
    rows.sort(key=lambda r: order[r['wave']])        # stable: each wave in its own order
    for r in rows:
        r.setdefault('stopped', '')
    return rows


def listed_rows(profiles: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """The planned rows that are not stopped (the plan lists them)."""
    return [r for r in planned_rows(profiles) if not r.get('stopped')]


# ---------------------------------------------------------------------------
# part D's weights and paths

def d_weights(context: str, wiring: str):
    """A part D read's four unscaled weights: its start's base weights (E183's `base_weights`: the family's for F, the
    fitted model's for A1 and for E174's cell, whose calyx is A1's) with APL->KC at the context's breadth exponent (E170's
    freeing: E161's `weighted` of E83's counted APL->KC weights by the family's breadth at k). Returns (weights, base
    weights, W, record)."""
    raise NotImplementedError


def cell_start(wiring: str):
    """E174's saved megamat read of the cell at 3141 on a wiring: (its APL-on parameters, the run)."""
    raise NotImplementedError


def cell_kws(wiring: str, panel: str = PANEL) -> dict:
    """The cell's model kwargs beside the family's, as E174 reads the cell (E136's `read_at` of A1 at the cell's
    coordinates): A1's arm kwargs and E136's `a1_kws` at the cell's coordinates (E174's `Cell.z`: pn_inhadd 3141,
    pn_inhsc E77's `inhsc_for(3141)` x1), E171's `base_kws` with the cell's coordinates in the fitted ones' place
    (A1 in its 'search' mode, RuntimeError otherwise)."""
    raise NotImplementedError


def build_cell(wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """The cell's model on megamat at `params` (E134's `build_family` with `cell_kws`), its four unscaled APL weights
    set in place as E183's `build_with` sets them (with each array's sha256 and the build's own before)."""
    raise NotImplementedError


def hold_and_run_cell(wiring: str, arm: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """A read at E174's cell: `build_cell` from the cell's saved megamat read's parameters (`cell_start`), the arm set
    (E191's `apply_arm`), both response counts of that read held (E191's `hold`, the gain's wider bracket for D-c),
    both conditions run with every stage saved and the claws read as E191 reads them under one APL
    (`one_apl_reader`), which must give the hold's outputs exactly. Returns E191's dict."""
    raise NotImplementedError


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: part P E190's `run_read` (its profiles from E190's files by their
    sha256, `point_weights`, `hold_and_run`); part D its weights (`d_weights`) through E191's `hold_and_run_arm` (the
    family and the fitted model) or `hold_and_run_cell` (the cell at 3141). Adds 'weights', 'base_weights', 'W',
    'factor_record'."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

READ_LIST = 'read_list.csv'
READ_LIST_GATED = 'read_list_gated.csv'


def read_list() -> pd.DataFrame:
    """read_list.csv and read_list_gated.csv after it (the folder made `fresh` first), every column as text but
    'order'."""
    raise NotImplementedError


def append_reads(rows: Sequence[dict], cap: int = READ_CAP, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to the read list after the last (a gated row to read_list_gated.csv; a tag listed before kept as it
    is), refusing past the cap or a wave's budget over both files. Returns the list (both)."""
    raise NotImplementedError


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    raise NotImplementedError


def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read by its tag (this experiment's read folders by default), None if absent."""
    raise NotImplementedError


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I."""
    raise NotImplementedError


def row_ready(row: Mapping, lock: Mapping, done: Optional[set] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not."""
    raise NotImplementedError


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` with its row in reads_<host>_<lane>.csv and its provenance."""
    raise NotImplementedError


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read is one of the lock's (or a gated read its gate listed)."""
    raise NotImplementedError


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`)."""
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of the read list in its order, by claims."""
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by wave and state."""
    raise NotImplementedError


def part_plan(log=print) -> pd.DataFrame:
    """Lists the lock's planned reads that are not stopped (no simulation)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part I

P_IDENTITIES: Tuple[str, ...] = ('Fvalidation2', 'Fmixtures', 'Fapl16', 'J')
CELL_IDENTITY = 'C3141'
IDENTITIES: Tuple[str, ...] = P_IDENTITIES + (CELL_IDENTITY,)


def part_identity(which: Sequence[str] = IDENTITIES, write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends."""
    raise NotImplementedError


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = P_IDENTITIES) -> str:
    """'exact', 'failed' or 'missing'."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock

DEFINITIONS: Dict[str, str] = {
    'points': ("J is E190f-joint-s3-free-x0p5 and B is E190f-aplbouton-s2-free-x0p5 (E190's points of record of the "
               "joint cell and of APL->bouton under one APL), each by the sha256 of its saved profile files (E190's "
               "profiles/, one file a site), as E190's read list holds them"),
    'bases': ("the unrefitted family (E190's F, E171's start F) and the fitted model (E136's A1, E171's start A1), each "
              "with its saved runs: the family's on megamat and the three panels on the eight wirings, the fitted "
              "model's on megamat on the eight wirings (E171's) and on the panels (E136's A1 reads, no path: 'stopped')"),
    'panels': ("validation2, the mixtures (the control mixtures gate; the kiwi mixtures beside, spread 0.117) and the "
               "APL16 input with APL on and off, the KC somata; megamat's 17 odors at 10^-3"),
    'draws': ("E190's label draws d1 and d2 of each point (its gates.json 5_choice: one permutation of the 36 free "
              "glomeruli at every site, kept within +-0.25 of the point's correlation), by the sha256 of their files"),
    'hold': ("part P: E184's panel path (E190's hold_and_run: E184's hold_and_run_panel off megamat, E183's "
             "hold_and_run on megamat), each read holding its base's two response counts on that panel (E161's "
             "hold_arm); part D: E191's hold (E161's hold_arm; the gain with E136's wider bracket of the tied APL "
             "factor, 0.01 to 10) at the start run's own two counts. A hold that ends at a bound gives no class"),
    'part_d_arms': ("the gain at the claws (olfsysm's apl_inh_divisive, E191's D-c) beside linear APL, at the family "
                    "with the breadth exponent at 1 and at 0.5; at the fitted model with the exponent at 0; at the "
                    "fitted model's calyx at the additive term 3141 (E174's cell BK_a3141_g1, the rule's PN gain), with "
                    "the exponent at 2 and at 0. An arm's base is the linear read in its context"),
    'breadth_exponent': ("E170's: APL->KC's unscaled weights are E83's counted per-claw weights times each KC's "
                         "breadth factor to the power k (E161's weighted, pyolfsysm.rebuild's breadth_weights), the "
                         "family's k 2; k 0 is the counted weights themselves"),
    'wirings_halves_readings_bars_spreads': ("E190's (by its lock's sha256): S real, P1, P2, M1 and T P3, P4, M2, M3; "
                                             "half a the fit half, half b the held-out half; T against half b of "
                                             "record, T against half a, S against half a and the eight wirings against "
                                             "all the flies; the bar 0.020 with twice the standard error; the stage "
                                             "bars and the panels' bars"),
    'budget': "261 reads at most, part I's five included; the entry's open points are written here with the choice made",
}
CLASSES: Dict[str, str] = {
    'change': "a change is from the point's or arm's base on the same wirings and flies",
    'pays': ("a held-out panel's KC-soma error is worse beyond its bar (validation2 0.038, the control mixtures 0.027, "
             "the APL16 somata 0.051 with APL on and 0.090 with APL off): the mean over the wirings read of the "
             "point's error minus its base's on the same wiring; the note names which"),
    'keeps_the_panels': "none is worse beyond its bar, and every band is kept (E190's 'holds on the panels')",
    'carries': ("keeps the panels, and validation2's, the control mixtures' or the APL16 somata's error with APL on is "
                "lower beyond its bar"),
    'by_glomerulus_on_other_odors': ("the point's panel error on T is lower than each draw's by more than the bar and "
                                     "twice the standard error of the per-wiring differences (per panel read with the "
                                     "draws: validation2, the APL16 somata with APL on and with APL off)"),
    'improves_by_rule_3': "E139's class on the eight wirings with the panels is 'holds' (E189's eight_classes)",
    'adds_to_the_fitted_model_and_keeps_its_panels': ("megamat lower than the fitted model's beyond the bar on the "
                                                      "eight wirings, and no megamat stage or panel worse than the "
                                                      "fitted model's beyond its spread"),
    'the_curve_rises': ("the first-order share kept at 16 training odors is at least 0.25, and above its value at 9 by "
                        "more than 0.15"),
    'part_d': ("E191's 'falls' (beyond the bar and twice its standard error on T against both halves, from the arm's "
               "base), 'passes the guard' (E139's class on the eight wirings 'improves'), 'holds on odors left out' "
               "and 'beyond the chance of the grid', with part D's arms as one choice; E184's 'adds to the fitted "
               "model' (on T against half b below the fitted model's by more than the bar and twice E136's standard "
               "error)"),
    'near_tie': "a class whose margin is inside twice its standard error: named, it turns no letter",
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c) that applies; the others beside',
    'z': 'An identity fails (1 in 30). It stops.',
    'a': 'A point carries (1 in 20). It goes to Tom and Yang with E190\'s fold failure beside. No base is named.',
    'b': ('A point keeps the panels and does not carry (1 in 8). By rule 3 as written it improves; by megamat\'s '
          'left-out odors it does not. Which test rules is Tom\'s and Yang\'s.'),
    'c': 'Every point pays at a panel (4 in 5). The fitted gains are megamat only by rule 3 as well.',
    'd': 'The fitted model changes a point\'s class (1 in 6).',
    'e': 'On other odors megamat\'s profile does what its shuffles do (3 in 5).',
    'f': 'The curve rises (1 in 5). A lead.',
    'g': 'A weaker breadth weighting keeps the claws\' gain\'s fall inside the guard (1 in 6).',
    'h': 'The gain at the claws without the weighting adds to the fitted model on megamat (1 in 5), inside the guard '
         '(1 in 12).',
    'i': 'At 3141 an arm lies under the fitted model by the bar (1 in 6), and holds (1 in 20).',
    'j': 'A realism flag on an APL16 read (1 in 5).',
    'closes': ("With (c) and none of (f), (g), (h): fitted static gains by glomerulus are megamat's odors' own by both "
               "tests, and static maps are closed with the gain at the claws. With (a), (b) or (f): the same fits with "
               "validation2's and the APL16 panel's somata in the loss become the next proposal. With (g), (h) or (i): "
               "the arm's panels are read here, and an arm that holds goes to Tom and Yang beside the fitted model."),
}
GATE_RULES: Dict[str, str] = {
    'other_wirings': ("an arm of part D goes to S's wirings if it falls on T against both halves (the gain against its "
                      "context's linear base), or lies under the fitted model by the bar (any part D read set, linear "
                      "or the gain, against the fitted model's own runs on T against both halves); at most four, the "
                      "largest falls below the fitted model on T against half b first; each with its base on S where "
                      "the base is the arm's context's linear read (32 reads at most)"),
    'panels': ("an arm read on the eight wirings goes to the panels if it then passes the guard (E139's class on the "
               "eight wirings 'improves'); at most two, the largest falls first; validation2, the mixtures and the "
               "APL16 input on T, with its base on each (48 reads at most). A panel path exists only for the family's "
               "contexts (E171's F starts on the panels); at the fitted model and at the cell the gate's reads are "
               "refused and the score says so"),
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read, with any flag posted as 'Realism flag:'. Megamat's response rate is held at "
    "the base's (0.0915 at the family, the flies' 0.0915) on every read. Each read's factor on APL is reported.",
    "Hard to defend, named in advance: J's 180 and B's 36 fitted gains, which E190's score marks as having no measured "
    "correlate; the additive term 3141, with next to no lateral inhibition.",
    "The breadth weighting spans about 25,000-fold at exponent 2, about 160-fold at 1 and about 13-fold at 0.5 (the "
    "planner's arithmetic). The gain at the claws stands for shunting at the claw.",
    "Concentrations: megamat is at 10^-3 on both sides, and no megamat number involves paa, euc or -aPine. Every APL16 "
    "read does: their model input is the ORN data within 1 log10 unit of the flies' concentrations.",
)
STATEMENTS: Tuple[str, ...] = (
    "Part P's reads are E190's run_read of a row holding the label's E190 profiles (site -> [file, sha256], checked on "
    "every read), in the base's context (E190's F or A1): E190's point_weights (E183's arm_weights of one raw part a "
    "site on E183's base_weights of the base) and E190's hold_and_run (E184's hold_and_run_panel off megamat, E183's "
    "hold_and_run on megamat), unchanged; saved in this experiment's folders.",
    "Part D's reads at the family and at the fitted model are E191's hold_and_run_arm in E191's contexts F and A1 (E171's "
    "starts: the family's saved megamat run; E136's A1 reads on T, E122's A1 evaluations on S) with the read's weights "
    "(`d_weights`) and the arm (E191's apply_arm: D-c E92's 'div' form; E191's one-APL reader); unchanged.",
    "Part D's reads at E174's cell are E191's apply_arm, hold and one-APL reader on the cell's model built as E174 reads "
    "it (E134's build_family with E136's A1 kwargs at the cell's coordinates; E171's base_kws with the cell's "
    "coordinates), the weights set in place as E183's build_with sets them, from E174's saved megamat read of the cell "
    "(its parameters, its two counts): `hold_and_run_cell`. No file of E174 or E191 is changed.",
    "Part I (keyed by this lock's sha256): 'Fvalidation2', 'Fmixtures' and 'Fapl16', every score 0 at all five sites "
    "through E190's point_weights and hold_and_run in F on the panel against E171's start of F on it (the family's "
    "saved run); 'J', J's profiles in F on megamat against E190's saved read F-E190f-joint-s3-free-x0p5_megamat_P3; "
    "'C3141', the cell at k 2 linear through hold_and_run_cell against E174's saved BK_a3141_g1_megamat_P3. Each "
    "passes with 0 differing spike counts and responses with APL on and off (the entry's); the hold's factors, the "
    "parameters' equality and the weights beside.",
    "Every read waits on part I's four of part P exact (outcome (z) when one fails); D3's reads wait on 'C3141' too. "
    "A failed 'C3141' is the entry's fallback, not (z): E174's cell did not start through E191's hold, D3 is dropped, "
    "and the score says so.",
    "The identities of record a read stands on beside part I: E183's panel identity for the family on a panel and "
    "E171's of A1 for the fitted model (E190's identities_of_record); E191's part I ('zero', 'E136') for part D's "
    "reads at the family and the fitted model; E174's part I for the cell.",
    "The read list holds the lock's planned reads that are not stopped, and the gated reads by their gates "
    "(read_list_gated.csv); nothing is listed past the cap (256 listed, 261 with part I) or a wave's budget.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='order', point="'in the table's order, the APL16 input first within each step'",
         chosen=("P1: the APL16 input, then validation2, then the mixtures; within a panel J then B; within a point "
                 "the eight wirings, S then T. P2: megamat on S (J then B), then the panels likewise (stopped). P3: the "
                 "APL16 input then validation2; within a panel Jd1, Jd2, Bd1, Bd2; T. Part D: D1, D2, D3; within a "
                 "wave its contexts, linear then the gain, T"),
         why="the entry's order; a lane reads the list forward or from its far end"),
    dict(id='p2_panels', point="the fitted model's panel reads (P2)", chosen=STOPPED['P2_panels'],
         why="the entry's function does not do what it says for A1; no fallback is given"),
    dict(id='cell_identity', point="part I's fifth read and the fallback for D3",
         chosen=("'C3141' gates D3's 16 reads alone: exact, D3 is read; failed, D3 is dropped by the entry's fallback "
                 "and the score says so (not outcome (z), which the four identities of part P carry)"),
         why="the entry: 'If E174's cell cannot start through E191's hold without changing either file, D3 is dropped'"),
    dict(id='cell_path', point="'E174's cell at 3141' through 'E191's hold'",
         chosen=("E174's cell BK_a3141_g1 (the fitted model's two calyx factors, APL->bouton x0.155 and KC-KC x3.24, "
                 "at the additive term 3141 and the gain x1 on E77's inhsc_for): its model built with E136's A1 "
                 "kwargs at the cell's coordinates, its start E174's saved megamat read (its parameters, its two "
                 "counts), held by E191's hold, the weights the fitted model's base weights at the context's exponent"),
         why="E191's hold_and_run_arm starts only from E171's bases; its hold takes any built model"),
    dict(id='lies_under', point="'lies under the fitted model by the bar'",
         chosen=("a part D read set (linear or the gain) whose megamat stage error on T is below the fitted model's "
                 "own runs (E171's A1 start) by more than the bar, against half b and against half a; its standard "
                 "error beside (a near-tie inside twice it)"),
         why="the entry names the bar only"),
    dict(id='one_choice', point="'with part D's arms as one choice'",
         chosen=("E191's folds by choice and chance of the grid over the five gain arms of part D together, each "
                 "arm's fall from its own context's linear base: per fold the arm with the largest fall on the other "
                 "folds' odors' entries against half a (none if none falls); the pooled falls on each fold's own "
                 "entries against half b; against each of E136's 20 odor-permuted halves a. With one context they are "
                 "E191's functions exactly (tested)"),
         why="the arms' bases differ (the family at k 1 and 0.5, the fitted model at k 0, the cell at k 2 and 0)"),
    dict(id='by_glomerulus', point="'by glomerulus on other odors': which panels",
         chosen=("per panel read with the draws (validation2 on; the APL16 somata on and off), on T: the point's "
                 "per-wiring error less each draw's below -bar on the mean and beyond twice its standard error (SD over "
                 "sqrt(n)); a point is 'by glomerulus' where it holds on at least one panel against both draws; (e) "
                 "where a point holds on none"),
         why="the entry names the panels of P3 and the rule, not how the panels combine"),
    dict(id='curve', point="'the curve over training odors'",
         chosen=("E190's map of J's and B's cells at the family (cell_map, no simulation); the ridge's first step "
                 "(E190's solve_candidates, 'ridge') solved without n = 1, 2, 4 and 8 odors (training on 16, 15, 13 and "
                 "9): megamat's 17 odors shuffled with seed 192 and dealt into floor(17 / n) groups of n, one solve "
                 "per group; the first-order share kept (E190's fold_keep's form on the map's predicted residuals: "
                 "the pooled fall of each group's step on its own odors' entries over the all-odor step's fall on the "
                 "same entries); beside, E190's simulated four-fold shares of record"),
         why="the entry names the counts and the share, not the draws"),
    dict(id='panel_class_d', point="'the fitted model changes a point's class' (d)",
         chosen=("a point whose class on the panels (pays, keeps the panels, carries) at the fitted model differs from "
                 "its class at the family; None while either is unread (the fitted model's panels are stopped)"),
         why="the entry names the letter only"),
    dict(id='adds_fitted_d', point="E184's 'adds to the fitted model' for a part D arm",
         chosen=("the arm's megamat stage error on T against half b, per wiring, less the fitted model's own (E171's "
                 "A1 start): its mean below -0.020 and below minus twice E184's se_of (the larger of half the family's "
                 "spread over the eight wirings against half b and the SD of the changes over 2)"),
         why="E184's rule at the fitted model"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E192's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E192\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E192')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'kind', 'point', 'base', 'context', 'label', 'arm', 'panel', 'wiring',
                               'profiles', 'stopped')
# the values of record the entry quotes (strength by odor, one-fly units, lower is better)
VALUES_OF_RECORD: Dict[str, object] = dict(
    flies_T_b=0.856, family_T_b=M.FAMILY_T_B, family_all8=M.FAMILY_ALL8, fitted_model_T_b=M.FITTED_MODEL,
    J_T_b=1.016, J_all8=0.852, B_T_b=1.007, B_all8=0.864, J_at_fitted_T_b=0.903, B_at_fitted_T_b=0.905,
    e184_eight_gains_T_b=1.060, k0_T_b=1.035, k0_gain_claws_T_b=1.008, simulated_fold_shares=[-0.04, -0.34],
    kiwi_mixtures_spread=0.117, bouton_share_family=0.71, bouton_share_k0_gain=0.34, bouton_share_synapses=0.105,
    e184_calibrated_pattern=dict(family=0.056, eight_gains=0.067, floor=0.029))
CURVE_COUNTS: Tuple[int, ...] = (1, 2, 4, 8)
CURVE_SEED = 192
CURVE_MIN_AT_16 = 0.25
CURVE_RISE = 0.15


def d_context_record(ctx: str) -> dict:
    """A part D context's record for the lock: its start, exponent, wave and words; the cell's coordinates and PN
    kwargs for the cell's."""
    c = D_CONTEXTS[ctx]
    out = dict(start=c['start'], exponent=c['exponent'], wave=c['wave'], words=D_CONTEXT_WORDS[ctx])
    if c['start'] == CELL_START:
        from experiments import E174_pn_gain_ladder as E174
        cell = E174.CELLS[CELL]
        out.update(cell=CELL, calyx=cell.calyx, term=cell.term, gain=cell.gain, z=cell.z(), pn_kws=cell.pn_kws(),
                   calyx_factors=dict(E174.CALYCES[cell.calyx]))
    return out


def lock_contents() -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the points and draws
    by their profiles' sha256, the bases, the panels, the hold, part D's contexts and arms, the waves with their
    budgets and planned reads (the stopped ones with why), part I, E190's wirings, halves, readings, bars and spreads
    (by its lock's sha256), the classes with their thresholds, the outcomes, the gates' rules, realism, STATEMENTS and
    OPEN_POINTS, with the other experiments' locks' sha256."""
    from experiments import E161_kc_specific_gains as E161
    from experiments import E171_oracle_coresponders_stages as E171
    from experiments import E174_pn_gain_ladder as E174
    E184 = M._e184()
    lk190 = M.require_lock(check_git=False)
    lk191 = N.require_lock(check_git=False)
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    prof = profiles_record()
    planned = planned_rows(prof)
    listed = [r for r in planned if not r['stopped']]
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        points={k: dict(prof[k], words=POINT_WORDS[k]) for k in POINTS},
        draws={k: prof[k] for k in DRAWS},
        bases={b: dict(words=BASE_WORDS[b], start="E171's start_of(" + repr(b) + ", wiring, panel)",
                       panels=list(E171.BASES[b].panels)) for b in P_BASES},
        panels=dict(read=list(PANELS), draws=list(DRAW_PANELS), gate=[list(k) for k in N.PANEL_HOLD_BARS],
                    beside=[['mixtures', 'kmix', 'on']], bars=dict(M.PANEL_BARS), kiwi_spread=0.117),
        hold=dict(part_p="E190's hold_and_run: E184's hold_and_run_panel off megamat, E183's hold_and_run on megamat",
                  part_d="E191's hold_and_run_arm (F, A1) and hold_and_run_cell (E174's cell), E191's hold",
                  form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  gain_apl_bracket=list(N.GAIN_APL_BRACKET),
                  targets="the start run's own two response counts (E161's family_counts)"),
        part_d=dict(arms={a: ARM_WORDS[a] for a in D_ARMS}, gain_form=N.GAIN_FORM['c'],
                    contexts={c: d_context_record(c) for c in D_CONTEXTS}, family_exponent=FAMILY_EXP),
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS), identity=IDENTITY_WIRING),
        e190=dict(lock_sha256=lk190['sha256'], readings=dict(M.DEFINITIONS)['readings'],
                  bars=dict(bar=BAR, se_times=SE_TIMES, stages=M.STAGE_BARS, panels=M.PANEL_BARS),
                  folds=E184.fold_odors(M._megamat_odors()), permutations=dict(n=M._e136().N_PERMS,
                                                                                seed=M._e136().PERM_SEED)),
        waves=WAVES, budget=BUDGET, read_cap=READ_CAP, n_identity_reads=N_IDENTITY_READS, gates=GATE_RULES,
        gate_budgets=GATE_BUDGETS, gate_max_arms=GATE_MAX_ARMS,
        reads=dict(planned=[{k: r[k] for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   n_listed=len(listed),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in WAVES if w != GATED},
                   listed_per_wave={w: sum(r['wave'] == w for r in listed) for w in WAVES if w != GATED},
                   n_part_p=sum(r['wave'].startswith('P') for r in planned),
                   n_part_d=sum(r['wave'].startswith('D') for r in planned)),
        stopped=STOPPED,
        identities=dict(wiring=IDENTITY_WIRING, part_p=list(P_IDENTITIES), cell=CELL_IDENTITY,
                        criterion="0 differing spike counts and responses with APL on and off (the entry's)",
                        j_against=M.read_tag(FAMILY, POINTS['J'], PANEL, IDENTITY_WIRING),
                        cell_against=E174.read_tag(E174.Read(CELL, PANEL, IDENTITY_WIRING))),
        classes=CLASSES, outcomes=OUTCOMES, values_of_record=VALUES_OF_RECORD,
        thresholds=dict(bar=BAR, se_times=SE_TIMES, panel_bars=M.PANEL_BARS, stage_bars=M.STAGE_BARS,
                        curve_counts=list(CURVE_COUNTS), curve_seed=CURVE_SEED, curve_min_at_16=CURVE_MIN_AT_16,
                        curve_rise=CURVE_RISE, e184_bar=E184.BAR, e184_improve_se=E184.IMPROVE_SE),
        realism=list(REALISM), statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        locks=dict(e190=lk190['sha256'], e191=lk191['sha256'], e184=_sha256_file(E184.LOCK_COPY),
                   e174=_sha256_file(E174.LOCK_COPY), e171=_sha256_file(E171.LOCK_COPY),
                   e161=_sha256_file(E161.LOCK_PATH)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E192_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits."""
    rec = lock_contents()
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
    """The committed lock (experiments/E192_lock.json committed with no uncommitted change, unless not `check_git`);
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


# ---------------------------------------------------------------------------
# step 0, the score, the gates (bodies in piece 2)

def part_step0(log=print) -> dict:
    """Step 0 (no simulation): the curve over training odors, who pays for the claws' gain, and of record every base's
    panel errors, the bars and the spreads."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The score (no simulation): the classes for every point and arm; the bands and the APL effect for every APL16
    read; the outcome letters as a pure function."""
    raise NotImplementedError


def part_gates(log=print) -> dict:
    """Lists part D's gated reads from the score's arm rows."""
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv for the model-output archive's params.csv."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'step0', 'identity', 'plan', 'list', 'read', 'score', 'gates', 'variants'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES), choices=IDENTITIES, help='--part identity: which')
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
        print(f'E192 variants.csv: {len(write_variants())} runs', flush=True)
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves)


if __name__ == '__main__':
    main()

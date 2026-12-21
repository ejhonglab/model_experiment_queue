#!/usr/bin/env python3
"""E198, megamat's bar at the flies' pulses, and the held-out panels of the one fall there that was never read at them
(experiment_priorities.md E198; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36; moved
in by hal 2026-12-21 10:54 on Tom's word of about 10:33; claimed by viki 2026-12-21 10:55; the planner's full text in the
shared directory's notes/E196_to_E199_entries_planner.md). Reads at fixed values named beforehand on the flies' pulse
runner: no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain (the family's eight wirings,
'first' claws pinned).

The design (the entry's; the lock, experiments/E198_lock.json, fixes it before any read):
- step I, the identities (IDENTITIES): 'e147', one of E147's model flies (the family with input fly f0 on P3) at the
  half-second pulse through part B's path against E147's saved run; 'e181', E181's accommodation arm at the additive
  term 3141 on P3 at megamat's 3 s pulse through part P's path against E181's saved run; beside them 'e181apl16', the
  same arm on the APL16 input at 2 s, and 'e181v2', E181's step-2 panel path on validation2 at 3 s (the cell with
  depletion at 0.01). The gate: 0 differing spike counts and responses, APL on and off; a stage matrix, a hold or spike
  times that differ stop the lanes as an error of the path, not (z) (E181's rulings, edit 2). A failed gate is (z).
- part B, the bar (36 reads): the unrefitted family with each of megamat's nine ORN flies' own input (E147's tables and
  hold) at megamat's 3 s pulse (E175's runner) on T's four wirings, P3 and P4 first (`simulate_fly`). The bar at 3 s is
  the SD (ddof 1) over these model flies of megamat's stage error against E136's held-out half (strength by odor), as
  E147's 0.063 was read (`b_values`, `bar_of`). Stop rule (`b_stop`): a hold that fails on more than 6 of part B's
  first 18 reads stops part B there, and the bar is "not readable at 3 s".
- part P, the panels (24 reads): E181's arm BK-a3141-g1-a500t (threshold accommodation, k 5.42 over 0.5 s, at the cell
  BK_a3141_g1), unchanged, by E181's step 2 (`E181.planned_reads('step2', [arm])`, E181's `read` with this
  experiment's folders): megamat at 3 s and the APL16 input at 2 s on the four S wirings, validation2 and the mixtures
  at 3 s on all eight.
- the classes: E181's (`E181.arm_record`), with the family and the fitted model as references; E181's bar 0.030 of
  record; the classes at 0.063 and at the new bar at 3 s beside, by E181's `apply_bar` of the same E139 class. Nothing
  is chosen and no base is named; no class of record changes.
- the outcomes (`outcome_letters`): (z) an identity fails or the bar is not readable; (a) the bar at 3 s is 0.070 or
  less, (b) between 0.070 and 0.094, (c) over 0.094; beside, (d) accommodation at 3141 holds at its panels, (e) it is
  megamat only, (f) a realism flag on an APL16 read.
- the budget: 68 reads at most, step I's included (64 planned).

Parts (CLI `--part`):
- step0 (no simulation): the record's numbers from E181's and E147's saved tables against the entry's, and the lock
  written to experiments/E198_lock.json and results/.../lock.json, the same bytes; commit the copy before any read;
- copy-lock: the committed lock copied to results/.../lock.json;
- identity [--which ...]: step I for the code as it stands (`code_state`), identity_<digest[:12]>.csv and .json;
- plan (no simulation): the lock's 64 rows listed in read_list.csv (a lane takes no B or P row before step I is exact);
- list: the listed rows with their state;
- read --lane <host>-<n> [--reverse] [--max-rss-gb G] [--waves B P] [--panels ...]: a lane by claims; exits 75 when
  its memory passes G after a read;
- score (no simulation): score.json, score_b.csv, score_apl16.csv, score_megamat.csv, score_classes.csv;
- variants: variants.csv for the model-output archive's params.csv.

Outputs: results/E198_pulse_bar_panels/ (lock.json, read_list.csv, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score*, variants.csv); runs in outputs/E198_pulse_bar_panels/read/ (of the
checkout the lane runs from, H.outputs_dir) and the archive's data/model_outputs/E198_pulse_bar_panels/read/ (E175's
layout: E134's step-3 files, every named window, the spike times).

Holds (CLAUDE.md, the entry): Pratyush's hemibrain only; no olfsysm change; no input factor (the input flies are E147's
recorded deviations); no fit, no search; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays out
(E134's lock); the mixtures held out (read, never in a loss).

Concentrations: megamat at 10^-3 on both sides. Every APL16 read involves paa, euc and -aPine, whose model input is the
ORN data within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE); megamat's do not.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part step0       # then commit experiments/E198_lock.json
    ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part copy-lock
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part identity
    ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part plan
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part read --lane <host>-<n> [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E198_pulse_bar_panels --part score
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
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as E181
from experiments import E190_glomerulus_apl_site_fits as M
from kcq import harness as H

EXPERIMENT = 'E198_pulse_bar_panels'
SCRIPT = 'experiments/E198_pulse_bar_panels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E198_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E198'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
CANONICAL_NAME = "megamat's bar at the flies' pulses, with the held-out panels of the fall there that had none"
SPEC_NOTE = 'notes/E196_to_E199_entries_planner.md'
PRIORITIES = 'experiment_priorities.md'
ENTRY = ("experiment_priorities.md item E198 (planned by " + PLANNER + "; moved in by hal 2026-12-21 10:54 as third, "
         "on Tom's word of 2026-12-21 about 10:33 in hal's terminal; claimed by viki 2026-12-21 10:55; the planner's "
         "text in " + SPEC_NOTE + ")")
EXIT_RESTART = P.EXIT_RESTART
DEFAULT_MAX_RSS_GB = 16.0

E147_RESULTS = 'E147_megamat_input_flies'
E181_RESULTS = 'E181_bound_and_depletion_terms'
PANEL = 'megamat'
APL16 = 'apl16'
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')       # E136's and E147's T, in their order
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
ALL_WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
HOLD_TOL = 0.005                          # E136's HOLD_TOL (E175's failed_holds, E147's is_held)

# ---------------------------------------------------------------------------
# part B: the family's model flies with each ORN fly's own input at megamat's 3 s pulse

B_SETTING = 'family'                      # E147's setting: the unrefitted family, its hold from the wiring's fit
FLIES: Tuple[str, ...] = tuple(f'f{i}' for i in range(9))   # E147's FLY_LABELS
B_WIRINGS: Tuple[str, ...] = T_WIRINGS    # "on T's four wirings ... P3 and P4 first"
B_PULSE = 3.0                             # E175's PULSES['megamat']
B_FIRST = 18                              # the stop rule: part B's first 18 reads (P3's and P4's nine model flies)
B_MAX_FAILED = 6                          # ... a hold failing on more than 6 of them stops part B
B_READING = 'held'                        # the bar's reading: against E136's held-out half


def fly_arm_name(fly: str) -> str:
    """Part B's arm name of an input fly: 'family-<fly>' (no '_': tags are '<arm>_<panel>_<wiring>')."""
    if fly not in FLIES:
        raise ValueError(f'{fly=}')
    return f'{B_SETTING}-{fly}'


def parse_fly_arm(arm: str) -> str:
    """The input fly of a part-B arm name (ValueError otherwise)."""
    m = re.fullmatch(rf'{B_SETTING}-(f\d)', str(arm))
    if not m or m.group(1) not in FLIES:
        raise ValueError(f'{arm!r} is not a part-B arm')
    return m.group(1)


def fly_arm(fly: str) -> 'P.Arm':
    """E175's Arm of a part-B read: the family (E175's base 'family') with no kwargs beside the pulse's timing; the
    input fly is the read's input, not a kwarg."""
    return P.Arm(fly_arm_name(fly), B_SETTING, '', (), f"{P.BASES[B_SETTING].description}; with input fly {fly}'s own "
                                                       "ORN input (E147's reproducible deviation)")


# ---------------------------------------------------------------------------
# part P: E181's accommodation arm at the additive term 3141, by E181's step 2

ACCOM_SPEC = E181.make_spec(E181.CELL_ARM, bound=E181.ACCOM)
ACCOM_ARM = ACCOM_SPEC.name               # 'BK-a3141-g1-a500t'

# ---------------------------------------------------------------------------
# step I: the identities (key -> what it reads, and the saved run it must return)

IDENTITY_WIRING = 'P3'
E147_IDENTITY_FLY = 'f0'
IDENTITY_PULSE = P.IDENTITY_PULSE         # 0.5 s
IDENTITIES: Dict[str, dict] = {
    'e147': dict(kind='fly', fly=E147_IDENTITY_FLY, panel=PANEL, wiring=IDENTITY_WIRING, pulse=IDENTITY_PULSE,
                 against=E147_RESULTS, against_tag=f'family_megamat_{E147_IDENTITY_FLY}_{IDENTITY_WIRING}',
                 words="one of E147's model flies (the family with input fly f0 on P3) at the half-second pulse "
                       "through part B's path, against E147's saved run (step 1)"),
    'e181': dict(kind='arm', arm=ACCOM_ARM, panel=PANEL, wiring=IDENTITY_WIRING, pulse=P.PULSES[PANEL],
                 against=E181_RESULTS, against_tag=f'{ACCOM_ARM}_{PANEL}_{IDENTITY_WIRING}',
                 words="E181's accommodation arm at 3141 on P3 at megamat's 3 s pulse through part P's path, against "
                       "E181's saved run (step 1)"),
    'e181apl16': dict(kind='arm', arm=ACCOM_ARM, panel=APL16, wiring=IDENTITY_WIRING, pulse=P.PULSES[APL16],
                      against=E181_RESULTS, against_tag=f'{ACCOM_ARM}_{APL16}_{IDENTITY_WIRING}',
                      words="beside: the same arm on the APL16 input at 2 s on P3, against E181's saved run (step 1)"),
    'e181v2': dict(kind='arm', arm='BK-a3141-g1-dep0.01', panel='validation2', wiring=IDENTITY_WIRING,
                   pulse=P.PULSES['validation2'], against=E181_RESULTS,
                   against_tag=f'BK-a3141-g1-dep0.01_validation2_{IDENTITY_WIRING}',
                   words="beside: E181's step-2 panel path on validation2 at 3 s on P3 (the cell with depletion at "
                         "0.01, an arm of E181's step 2), against E181's saved run"),
}
IDENTITY_KEYS: Tuple[str, ...] = tuple(IDENTITIES)
IDENTITY_GATE = ("0 differing spike counts and responses, APL on and off, and the saved run found (a failure is outcome "
                 "(z)); a stage matrix beyond E175's WINDOW_TOL, a hold's parameter or factor beyond a relative 1e-12 "
                 "of the saved run's (E181's HOLD_PARAM_RTOL) or spike times that differ stop the lanes as an error of "
                 "the path, not (z) (E181's rulings, edit 2); a value within 1e-12 and not equal is a last-bit row, "
                 "named, gating nothing; for 'e147' the input's sha256 against the saved run's is a gate row too")

# ---------------------------------------------------------------------------
# the read list

WAVES: Dict[str, dict] = {
    'I': dict(words="step I: the identities", budget=len(IDENTITIES)),
    'B': dict(words="part B: the 36 model flies at 3 s, P3 and P4 first", budget=len(FLIES) * len(B_WIRINGS)),
    'P': dict(words="part P: accommodation at 3141 at its panels, by E181's step 2", budget=E181.COUNTS['step2']),
}
LANE_WAVES: Tuple[str, ...] = ('B', 'P')  # a lane's waves; step I is made by --part identity
BUDGET = 68
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'arm', 'panel', 'wiring', 'fly', 'pulse', 'check', 'listed',
                                 'listed_host', 'listed_commit')
LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'arm', 'panel', 'wiring', 'fly', 'pulse', 'check')


def identity_tag(key: str) -> str:
    """Step I's row tag: 'identity-<key>'."""
    if key not in IDENTITIES:
        raise ValueError(f'{key=}')
    return f'identity-{key}'


def b_tag(fly: str, wiring: str) -> str:
    """'family-<fly>_megamat_<wiring>' (E175's read_tag of the part-B arm)."""
    return P.read_tag(P.ReadPt(fly_arm_name(fly), PANEL, wiring))


def identity_rows() -> List[dict]:
    """Step I's rows, in IDENTITIES' order."""
    out = []
    for k, d in IDENTITIES.items():
        out.append(dict(tag=identity_tag(k), wave='I', arm=fly_arm_name(d['fly']) if d['kind'] == 'fly' else d['arm'],
                        panel=d['panel'], wiring=d['wiring'], fly=d.get('fly', ''), pulse=float(d['pulse']), check=k))
    return out


def b_rows() -> List[dict]:
    """Part B's 36 rows: per wiring of B_WIRINGS (P3, P4, M2, M3), the nine input flies f0 ... f8."""
    return [dict(tag=b_tag(f, w), wave='B', arm=fly_arm_name(f), panel=PANEL, wiring=w, fly=f, pulse=B_PULSE,
                 check='') for w in B_WIRINGS for f in FLIES]


def p_rows() -> List[dict]:
    """Part P's 24 rows: E181's step 2 of the accommodation arm at 3141 in its order (megamat and the APL16 input on S,
    then validation2 and the mixtures on the eight wirings, T before S)."""
    out = []
    for spec, pt in E181.planned_reads('step2', [ACCOM_ARM]):
        out.append(dict(tag=P.read_tag(pt), wave='P', arm=pt.arm, panel=pt.panel, wiring=pt.wiring, fly='',
                        pulse=float(P.PULSES[pt.panel]), check=''))
    return out


def planned_rows() -> List[dict]:
    """Every planned row in the list's order: step I, part B, part P (64)."""
    return identity_rows() + b_rows() + p_rows()


def b_first_tags() -> List[str]:
    """The tags of part B's first B_FIRST reads (P3's and P4's)."""
    return [r['tag'] for r in b_rows()[:B_FIRST]]


# ---------------------------------------------------------------------------
# the bars, the record and the outcomes (the entry's)

BAR_OF_RECORD_3S = E181.BARS['flies']     # 0.030: E181's classes keep it
BAR_HALF_SECOND = 0.063                   # Tom, 2026-12-20 10:40: E147's spread over T's 36 model flies at 0.5 s
THRESHOLDS: Tuple[float, float] = (0.070, 0.094)   # (a) / (b) / (c): the bar against the falls on record
# the record (E181's score at the flies' pulses, on T against the held-out half): the registered names
RECORD_NAMES: Dict[str, str] = {
    'family': 'E175:family@record', 'fitted': 'E175:fitted@record', 'cell': 'E178:BK-a3141-g1@record',
    'dep0.01': 'E181:BK-a3141-g1-dep0.01@record', 'dep0.03': 'E181:BK-a3141-g1-dep0.03@record',
    'accom': f'E181:{ACCOM_ARM}@record'}
RECORD_WORDS: Dict[str, str] = {
    'cell': "the fitted model's calyx at the additive term 3141",
    'dep0.01': 'the same with a depletion at the PN boutons, 0.01 over 1 s',
    'dep0.03': 'the same, 0.03 over 1 s',
    'accom': 'the same with accommodation (strength 5.42, 0.5 s)'}
# the three falls on record that (a) to (c) read (the cell's own fall, -0.034, is under 0.063 already)
FALLS: Tuple[str, ...] = ('dep0.01', 'dep0.03', 'accom')
# the entry's table of record (rounded to 3 decimals) and its other quoted numbers
QUOTED: Dict[str, float] = {
    'fitted': 1.009, 'cell': 0.975, 'dep0.01': 0.943, 'dep0.03': 0.915, 'accom': 0.939,
    'change cell': -0.034, 'change dep0.01': -0.067, 'change dep0.03': -0.094, 'change accom': -0.070,
    'se': 0.015, 'flies': 0.856, 'bar of record': 0.030, 'cmix dep0.03': 0.846, 'cmix family': 0.766,
    'cmix spread': 0.027, 'e147 bar': 0.063}
QUOTED_TOL = 0.001

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E198_pulse_bar_panels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E198_pulse_bar_panels/[part] (created; H.outputs_dir, the checkout the lane runs from, as
    E195's)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _results(name: str) -> Path:
    """Another experiment's results folder (DIRS 'results_<name>' in tests)."""
    return Path(DIRS[f'results_{name}']) if f'results_{name}' in DIRS else H.shared_dir() / 'results' / name


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb


def _str_keys(x):
    """`x` with every dict key JSON can take: a tuple key (the panels' values are keyed by (input, panel, condition))
    joined with '|', any other non-string key as str (E195's, for score.json)."""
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
            flat[c] = flat[c].map(lambda x: json.dumps(_js(_str_keys(x))) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# the code a read rests on (E175's and E181's form): a lane needs step I made for its code state

CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E147_megamat_input_flies.py', 'experiments/E147_reads.py', 'experiments/E147_lock.json',
    'experiments/E177_bouton_depletion_pulses.py', 'experiments/E178_additive_term_pulses.py',
    'experiments/E181_lock.json') + tuple(f for f in E181.CODE_FILES)
_STATE: Dict[str, object] = {}


def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """E175's `code_state` over CODE_FILES (or `files`): each file's sha256, olfsysm's build and `digest`."""
    return P.code_state(CODE_FILES if files is None else files, root, build_sha256)


def current_state() -> dict:
    """The code state of this process, read once (a lane runs the code it imported at its start)."""
    if not _STATE:
        _STATE.update(code_state())
    return dict(_STATE)


def _import_read_path() -> None:
    import importlib
    for f in CODE_FILES:
        if f.endswith('.py') and f != SCRIPT:
            importlib.import_module(f[:-len('.py')].replace('/', '.'))


def lane_code_state() -> dict:
    """The code state a lane or step I runs: `code_state` before and after the read path's modules are imported, which
    must agree (RuntimeError otherwise); kept as this process's (`current_state`)."""
    before = code_state()
    _import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    _STATE.clear()
    _STATE.update(state)
    return state


# ---------------------------------------------------------------------------
# the read paths

def hold_fly(arm: str, z: Mapping[str, float], wiring: str, orn: pd.DataFrame, p0: Optional[Mapping[str, float]],
             lock134: Mapping, extra_kws: Mapping, label: str = LABEL) -> dict:
    """E147's hold of a model fly (E147_reads' `hold_with_input`, line for line: E136's arm `arm` on `wiring` at
    coordinates `z` applied to `p0`, both response rates held at megamat's operating point, E134's held targets, by
    E77's `hold_rates` on E83's simulator with the input `orn` and the lab input's breadth) with `extra_kws` (the
    pulse's timing, E175's `timing_kws`) added to the model's kwargs last, as E136's `hold_at` adds its `extra_kws`.
    Returns `hold_with_input`'s dict."""
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E147_reads as R147
    from experiments.E77_input_screen import hold_rates
    with R147.e136() as F:
        base = F.base_arm(arm)
        a = F.ARMS[base]
        p0 = F.start_params(wiring)[0] if p0 is None else {k: float(v) for k, v in p0.items()}
        if 'kckc_fixed' in a.kws:
            p0['wKCKC_scale'] = float(a.kws['kckc_fixed'])
        for k, v in z.items():
            if k in F.FACTORS:
                for kk in F.FACTORS[k]:
                    p0[kk] = p0[kk] * float(np.exp(v))
        ct = F.CLAW_THR_UNIT * float(z['claw_thr']) if 'claw_thr' in z else None
        kws = dict(F.arm_kws(base), **({'claw_thr': ct} if ct else {}))
        if base == 'A1':
            kws.update(F.a1_kws(wiring, PANEL, orn, z))
        kws.update(dict(extra_kws))
        Pp = E83.wiring_parts(wiring)
        targets = F.read_targets(wiring, PANEL, orn.shape[1], lock134)
        rng = F.HOLD_RANGE_DIVISIVE_APL if kws.get('apl_inh_divisive') else F.HOLD_RANGE
        off_extra = F.off_extra_of(base, p0)
    hold = hold_rates(lambda: E83.build_simulator(wiring, orn=orn, breadth=Pp['breadth'], params=dict(p0),
                                                  extra_kws=kws or None),
                      target_off=targets[0], target_on=targets[1], params=dict(p0), label=label, apl_bracket=rng,
                      off_extra=off_extra)
    return dict(hold=hold, kws=kws, orn=orn, breadth=Pp['breadth'], claw_thr=ct, targets=tuple(targets), p0=p0,
                off_extra=off_extra)


def simulate_fly(fly: str, wiring: str, pulse: float = B_PULSE,
                 windows: Optional[Mapping[str, Tuple[float, float]]] = None,
                 record: Optional[Mapping[str, str]] = None, label: str = LABEL) -> dict:
    """Part B's read without claiming or saving: E147's model fly (the family with input fly `fly`'s own input, E147's
    `input_fly`; its hold from the wiring's fit, E147_reads' `setting_model`) held at megamat's operating point with the
    pulse's timing passed through (`hold_fly`), built again at the held parameters (E134's `build_family`) and both
    conditions run by E175's `run_conditions` (the spike times, every window of `windows_for(megamat, pulse)` and its
    record), which must give the hold's outputs exactly. Returns E175's `simulate_read` dict (out, spikes, hold, built,
    kws, targets, p0, pulse, windows, record, seconds, peak_rss_gb) with fly, start and input_sha256."""
    from experiments import E134_population_baseline as B
    from experiments import E147_megamat_input_flies as A147
    from experiments import E147_reads as R147
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    pulse = float(pulse)
    if windows is None or record is None:
        w0, r0 = P.windows_for(PANEL, pulse)
        windows = w0 if windows is None else windows
        record = r0 if record is None else record
    lock147 = A147.require_lock()
    lock134 = R.require_lock()
    t0 = time.time()
    P.reset_peak_rss()
    orn = R147.input_of(fly, PANEL)
    m = R147.setting_model(B_SETTING, wiring, lock147)
    h = hold_fly(m['arm'], m['z'], wiring, orn, m['p0'], lock134, P.timing_kws(pulse), label=label)
    hold, kws = h['hold'], h['kws']
    with R147.e136() as F:
        claw_reader = F.claw_reader_of(m['arm'])
    built = B.build_family(wiring, PANEL, hold['params'], orn=orn, extra_kws=kws or None)
    out, spikes = P.run_conditions(built, hold['params'], hold['params_off'], windows, record, claw_reader=claw_reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {fly} {wiring} {c}: the run differs from the hold's outputs")
    return dict(out=out, spikes=spikes, hold={k: v for k, v in hold.items() if k not in ('on', 'off')}, built=built,
                kws=kws, targets=tuple(h['targets']), p0=h['p0'], pulse=pulse, windows=dict(windows),
                record=dict(record), seconds=round(time.time() - t0, 1), peak_rss_gb=round(P.peak_rss_gb(), 2),
                fly=fly, start=m['start'], input_sha256=frame_sha256(orn))


def save_fly_read(row: Mapping, rr: Mapping, lane: str, ctx: 'P.Ctx') -> dict:
    """A part-B read saved as E175's `save_read` saves one (the spike times, E134's step-3 layout with every window,
    <tag>_run.json last, in each of ctx.dirs; its row by E175's `read_row` in <root>/reads_<host>_<lane>.csv; its
    provenance, H.model_provenance, in <root>/provenance_read_<host>_<lane>.json), with the input fly beside: its
    label and E134 key, the deviation's variant, E147's tag of the same model fly at 0.5 s, the hold's start and whether
    the hold failed (`hold_fails`). Returns the row."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E147_megamat_input_flies as A147
    from kcq import stage_readings as R
    tag, fly, wiring = str(row['tag']), str(row['fly']), str(row['wiring'])
    arm = fly_arm(fly)
    pt = P.ReadPt(arm.name, PANEL, wiring)
    if P.read_tag(pt) != tag:
        raise ValueError(f'{tag}: not the tag of {pt}')
    built, hold = rr['built'], rr['hold']
    fly_info = dict(wave='B', setting=B_SETTING, fly=fly, fly_key=A147.fly_key(fly), input_variant=A147.DEVIATION,
                    e147_tag=A147.point_tag(B_SETTING, PANEL, fly, wiring), start=rr['start'],
                    input_sha256=rr['input_sha256'])
    info = dict(model=B.FAMILY, wiring=wiring, panel=PANEL, reading='read', arm=arm.name, base=arm.base,
                adaptation='', arm_kws={}, e136_arm=P.BASES[arm.base].e136_arm, z={}, params=hold['params'],
                params_off=hold['params_off'], p_start=rr['p0'], pulse=rr['pulse'], timing=P.timing_kws(rr['pulse']),
                windows={k: list(v) for k, v in rr['windows'].items()}, record=dict(rr['record']),
                model_kws={k: (v if np.isscalar(v) else str(v)) for k, v in rr['kws'].items()},
                hold={k: v for k, v in hold.items() if k not in ('params', 'params_off', 'history', 'breadth')},
                experiment=ctx.experiment, lock_sha256=ctx.lock_sha256, code_digest=ctx.code_digest, tag=tag,
                host=_host(), time=_now(), **fly_info)
    conds = {c: {k: v for k, v in st.items() if not k.startswith('_')} for c, st in rr['out'].items()}
    P.save_spike_times(tag, rr['spikes'], ctx.dirs)
    R.save_step3_run(tag, conds, built.meta, built.orn, info, ctx.dirs)
    rec = P.read_row(pt, arm, {}, rr, lane, ctx)
    rec.update(fly_info)
    rec.update(n_on=P.n_responses(rr['out']['on']['responses']), n_off=P.n_responses(rr['out']['off']['responses']))
    rec['hold_fails'] = hold_fails(rec)
    F._append_row(ctx.root / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = ctx.root / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=ctx.script, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=hold['params'], params_off=hold['params_off'], fly=fly_info,
                               timing=P.timing_kws(rr['pulse']), model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read by its tag (E175's `load_read_run` without the other windows, so that its stages are the windows
    of record), from this experiment's folders by default; None if absent."""
    dirs = list(dirs) if dirs is not None else read_dirs()
    fresh(*[d for d in dirs if Path(d).exists()])
    return P.load_read_run(tag, dirs=dirs, windows=False)


# ---------------------------------------------------------------------------
# step I

def _identity_base(key: str, rr: Mapping, info: Mapping) -> dict:
    d = IDENTITIES[key]
    return dict(check=key, name=str(d.get('arm') or fly_arm_name(d['fly'])), wiring=d['wiring'], panel=d['panel'],
                against=f"{d['against']}:{d['against_tag']}", pulse=rr['pulse'], seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'], ref_host=info.get('host'), ref_time=info.get('time'))


def input_gate(sha: str, saved_sha: Optional[str], orn: pd.DataFrame, saved: Optional[pd.DataFrame]) -> dict:
    """The 'e147' check's input row by E147's own rule (`check_inputs_detail`): the same input when the hashes agree,
    or, when they do not, when every entry is within E147's INPUT_ATOL of the saved `<tag>_orn.parquet`, compared by
    position (the hash is of the floats' bytes, and E85's least-squares map rounds by the host's BLAS, so the same
    input built on another host can differ in its last bits). No hash match and no saved input, a shape that differs or
    an entry beyond INPUT_ATOL is a different input. Returns {'value', 'differ'}."""
    from experiments import E147_megamat_input_flies as A147
    head = f"{str(sha)[:12]} / {str(saved_sha)[:12]}"
    if sha == saved_sha:
        return dict(value=head, differ=0)
    if saved is None:
        return dict(value=f'{head}; no saved input', differ=1)
    a, b = np.asarray(orn, dtype=float), np.asarray(saved, dtype=float)
    if a.shape != b.shape:
        return dict(value=f'{head}; shapes {a.shape} / {b.shape}', differ=1)
    worst = float(np.nanmax(np.abs(a - b))) if a.size else 0.0
    same = bool(np.array_equal(np.isnan(a), np.isnan(b)) and worst <= A147.INPUT_ATOL)
    return dict(value=f'{head}; largest difference {worst:.3g} Hz against INPUT_ATOL {A147.INPUT_ATOL:g}',
                differ=int(not same))


def identity_one(key: str, lock: Mapping, log=print) -> List[dict]:
    """One check of step I through this experiment's path against the saved run it must return, as E181's
    `identity_one`: E178's `compare_run` (the gate rows: counts and responses; the window rows; the spike times where
    saved), E181's `hold_rows` (to a relative 1e-12) and, for an arm, E181's `definition_rows`; for 'e147' the input's
    sha256 against the saved run's as a gate row. 'e147' runs `simulate_fly` at the half-second pulse with E175's
    identity windows (the onset; E134's reading as the record); an arm runs E175's `simulate_read` of E181's arm at the
    lock's coordinates and its panel's pulse (E181's `read`'s call)."""
    from experiments import E147_megamat_input_flies as A147
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E147_reads as R147
    from experiments import E178_additive_term_pulses as E178
    d = IDENTITIES[key]
    tag = d['against_tag']
    D.check_memory()
    if d['kind'] == 'fly':
        dirs = A147.run_dirs(1, B_SETTING, d['wiring'], d['fly'])
        info = E181.saved_info(tag, dirs)
        rr = simulate_fly(d['fly'], d['wiring'], pulse=float(d['pulse']), windows={'onset': P.E173_WINDOWS['onset']},
                          record={}, label=f'{LABEL} identity {key}')
        base = _identity_base(key, rr, info)
        rows = E178.compare_run(rr, tag, dirs, base, spikes=None)
        if info:
            saved = A147.saved_input(tag, 1, B_SETTING, d['wiring'], d['fly'])
            rows.append(dict(base, kind='gate', gate=True, item='input sha256',
                             **input_gate(rr['input_sha256'], info.get('input_sha256'), R147.input_of(d['fly'], PANEL), saved)))
            rows += E181.hold_rows(rr['hold'], info, base)
    else:
        spec = E181.parse_spec(d['arm'])
        z = lock_z(lock, spec.base)
        dirs = E181.read_dirs()
        info = E181.saved_info(tag, dirs)
        rr = P.simulate_read(spec.arm(), d['panel'], d['wiring'], z, label=f'{LABEL} identity {key}',
                             **E181.half_kws(spec))
        base = _identity_base(key, rr, info)
        spikes = P.load_spike_times(tag, dirs)
        rows = E178.compare_run(rr, tag, dirs, base, spikes=spikes)
        if spikes is None and info:
            rows += [dict(base, kind='beside', gate=False, item=f'{c} spike times', differ=1,
                          value='the saved spike times not found') for c in ('on', 'off')]
        if info:
            rows += E181.hold_rows(rr['hold'], info, base)
        rows += E181.definition_rows(spec, z, info, base)
    del rr
    gc.collect()
    return rows


def identity_summary(rows: Sequence[Mapping]) -> dict:
    """One check's record from its rows (pure): 'exact' where every gate row has 0 differing (outcome (z) otherwise),
    'windows_equal', 'hold_same_point' and 'spikes_equal' where every window, hold and spike-times row has (otherwise
    the lanes stop, an error of the path, not (z)), the failed and differing rows, the last-bit rows, the seconds."""
    tab = pd.DataFrame(list(rows))
    if not len(tab):
        return dict(exact=False, windows_equal=False, hold_same_point=False, spikes_equal=False, failed=['no rows'])
    kind = tab['kind'].astype(str) if 'kind' in tab else pd.Series('beside', index=tab.index)
    differ = pd.to_numeric(tab['differ'], errors='coerce').fillna(1)
    spk = tab['item'].map(E181.is_spike_times_row) & (kind == 'beside')
    cols = [c for c in ('item', 'value') if c in tab]

    def bad(mask) -> List[dict]:
        return tab[mask & (differ != 0)][cols].to_dict('records')

    last = []
    if 'last_bits' in tab:
        lb = pd.to_numeric(tab['last_bits'], errors='coerce').fillna(0) != 0
        last = tab[lb][[c for c in ('item', 'value', 'rel_diff', 'ref_host') if c in tab]].to_dict('records')
    return dict(exact=bool(((kind == 'gate') & (differ != 0)).sum() == 0 and (kind == 'gate').any()),
                windows_equal=bool(((kind == 'window') & (differ != 0)).sum() == 0),
                hold_same_point=bool(((kind == 'hold') & (differ != 0)).sum() == 0),
                spikes_equal=bool((spk & (differ != 0)).sum() == 0),
                failed=bad(kind == 'gate'), windows_differ=bad(kind == 'window'), hold_differ=bad(kind == 'hold'),
                spikes_differ=bad(spk), beside_differ=bad((kind == 'beside') & ~spk), last_bits=last,
                n_rows=int(len(tab)),
                seconds=float(pd.to_numeric(tab.get('seconds'), errors='coerce').max()) if 'seconds' in tab else None,
                peak_rss_gb=float(pd.to_numeric(tab.get('peak_rss_gb'), errors='coerce').max())
                if 'peak_rss_gb' in tab else None)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """Step I for the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those either was amended from (E195's form)."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def check_state(rec: Mapping) -> str:
    """One check's state from its record (pure): 'failed' (a gate row differs: (z)), 'differs' (the gate exact; a stage
    matrix, a hold or spike times differ: an error of the path), 'exact', or 'missing' without a record."""
    if not rec:
        return 'missing'
    if not rec.get('exact'):
        return 'failed'
    if not (rec.get('windows_equal') and rec.get('hold_same_point') and rec.get('spikes_equal')):
        return 'differs'
    return 'exact'


def states_of(rec: Mapping, chain: set, digest: str, which: Sequence[str] = IDENTITY_KEYS) -> Dict[str, str]:
    """Per check of `which` its state in an identity record (pure): a check made under another lock or code state is
    'missing'."""
    out = {}
    for k in which:
        r = ((rec or {}).get('checks') or {}).get(k) or {}
        ok = r and r.get('lock_sha256') in chain and r.get('code_digest') == digest
        out[k] = check_state(r) if ok else 'missing'
    return out


def combine_states(states: Mapping[str, str]) -> str:
    """Step I's state from its checks' (pure): 'failed' if any failed, else 'differs' if any differs, else 'exact' if
    all are exact, else 'missing'."""
    v = list(states.values())
    if any(s == 'failed' for s in v):
        return 'failed'
    if any(s == 'differs' for s in v):
        return 'differs'
    return 'exact' if v and all(s == 'exact' for s in v) else 'missing'


def identity_state(lock: Optional[Mapping] = None, digest: Optional[str] = None,
                   which: Sequence[str] = IDENTITY_KEYS) -> str:
    """'exact' (every check of `which` exact, with its stage matrices, hold and spike times the saved run's), 'failed'
    (a check's gate failed: outcome (z)), 'differs' (an error of the path: the lanes stop, not (z)) or 'missing', under
    the lock (or one it was amended from) for the code state `digest` (the running code's by default)."""
    lock = lock if lock is not None else require_lock(check_git=False)
    digest = str(digest if digest is not None else current_state()['digest'])
    fresh(out_dir())
    rec = _read_json(identity_paths(digest)[1])
    return combine_states(states_of(rec, _lock_chain(lock), digest, which))


def part_identity(which: Sequence[str] = IDENTITY_KEYS, log=print) -> dict:
    """Step I under the committed lock for the code as it stands (`lane_code_state`): each check of `which` not yet
    exact under this lock and code state made (`identity_one`) and recorded as it ends in identity_<digest[:12]>.json
    (per check its summary, `identity_summary`, the lock's sha256 and the code digest; the code state and the model's
    provenance) and its rows in the .csv; a check not exact is made again, its earlier record kept under 'before'. An
    error of the path (an exception) is recorded as a failed check with its traceback. Returns the record."""
    from experiments import E134_population_baseline as B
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
        st = states_of(rec, chain, digest, (k,))[k]
        if st == 'exact':
            log(f'{LABEL} identity {k}: exact under this lock and code state {digest[:12]}; not made again')
            continue
        t0 = time.time()
        r = dict(lock_sha256=lock['sha256'], code_digest=digest, host=_host(), time=_now(),
                 threads=os.environ.get('OMP_NUM_THREADS'), words=IDENTITIES[k]['words'], **_commits())
        try:
            rows = identity_one(k, lock, log)
            r.update(identity_summary(rows))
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
        rec.update(states=states_of(rec, chain, digest), state=combine_states(states_of(rec, chain, digest)),
                   lock_sha256=lock['sha256'], time=_now(), host=_host())
        _write_json(jp, rec)
        log(f"{LABEL} identity {k}: {check_state(r)} (gate rows failed {len(r.get('failed') or [])}, windows "
            f"{len(r.get('windows_differ') or [])}, hold {len(r.get('hold_differ') or [])}, spike times "
            f"{len(r.get('spikes_differ') or [])}, last-bit rows {len(r.get('last_bits') or [])}), "
            f"{r['seconds_total']:.0f} s{', ' + r['error'] if 'error' in r else ''}")
        for x in r.get('last_bits') or []:
            log(f'{LABEL} identity {k}: a last-bit row (gating nothing; name it with both hosts): {x}')
        for x in (r.get('beside_differ') or []):
            log(f'{LABEL} identity {k}: beside, differs: {x}')
    if 'model' not in rec:
        rec['model'] = H.model_provenance(orn_deltas=B.panel_input(PANEL))
        _write_json(jp, rec)
    log(f"{LABEL} identity: step I is {rec.get('state')} for the code state {digest[:12]} ({rec.get('states')})")
    return rec


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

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


def append_reads(rows: Sequence[Mapping], budget: int = BUDGET,
                 budgets: Optional[Mapping[str, int]] = None) -> pd.DataFrame:
    """Adds rows to the read list after the last (a tag listed before kept as it is), refusing past the budget (68,
    step I's included) or a wave's budget. Returns the list."""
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
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS))], ignore_index=True)
    df['order'] = df['order'].astype(int)
    over = {w: n for w, n in df.groupby('wave').size().to_dict().items() if n > budgets.get(w, 0)}
    if len(df) > int(budget) or over:
        raise RuntimeError(f"the read list would pass the budget ({len(df)} of {budget}) or a wave's ({over})")
    tmp = out_dir() / f'.{READ_LIST}.{_host()}.{os.getpid()}.tmp'
    df[list(LIST_COLUMNS)].to_csv(tmp, index=False)
    os.replace(tmp, out_dir() / READ_LIST)
    return df


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed row is one of the lock's planned rows with its keys, and the list within the
    budget."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    for r in rl.to_dict('records'):
        f = fixed.get(r['tag'])
        if f is None or any(str(f[k]) != str(r[k]) for k in LIST_KEYS if k not in ('tag', 'pulse')) or \
                float(f['pulse']) != float(r['pulse']):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")
    if len(rl) > int(lock.get('budget', BUDGET)):
        raise RuntimeError(f"{len(rl)} listed reads, over the budget {lock.get('budget', BUDGET)}")


def reads_table() -> pd.DataFrame:
    """The done reads: every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first), with
    a 'tag' column."""
    fresh(out_dir())
    return P.reads_table(out_dir())


def hold_fails(row: Mapping, tol: float = HOLD_TOL) -> bool:
    """Whether a read's hold failed (pure; E175's `failed_holds` rule, E139's, which is E147's `is_held` negated on
    the rates): at a bound of its bracket, or a response rate, APL on or off, more than `tol` (relative) from its
    target."""
    if P._truthy(row.get('at_bound_thr')) or P._truthy(row.get('at_bound_apl')):
        return True
    for c in ('on', 'off'):
        try:
            t, r = float(row[f'frac_{c}_target']), float(row[f'rate_{c}'])
        except (KeyError, TypeError, ValueError):
            return True
        if not (t > 0 and abs(r - t) / t <= tol):
            return True
    return False


def holds_of(rt: pd.DataFrame, tags: Sequence[str]) -> Dict[str, bool]:
    """{tag: whether its hold failed} for the done reads among `tags` (pure on the reads table)."""
    if not len(rt):
        return {}
    want = set(tags)
    return {str(r['tag']): hold_fails(r) for r in rt.to_dict('records') if str(r['tag']) in want}


def b_stop(fails: Mapping[str, bool], first: Sequence[str], max_failed: int = B_MAX_FAILED) -> dict:
    """The stop rule on part B's first reads (pure): of `first` (the first 18 tags) those done (in `fails`) and those
    whose hold failed; 'stopped' once more than `max_failed` have failed (part B stops there, whatever is left of it),
    'complete' once all are done."""
    done = [t for t in first if t in fails]
    failed = [t for t in done if fails[t]]
    return dict(n_first=len(first), n_done=len(done), n_failed=len(failed), failed=failed, max_failed=int(max_failed),
                stopped=len(failed) > int(max_failed), complete=len(done) == len(first))


def b_state(rt: Optional[pd.DataFrame] = None) -> dict:
    """The stop rule on the reads made (`b_stop` of part B's first 18)."""
    rt = reads_table() if rt is None else rt
    return b_stop(holds_of(rt, b_first_tags()), b_first_tags())


def row_ready(row: Mapping, lock: Mapping, rt: Optional[pd.DataFrame] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: step I's rows are made by --part identity; a row of part B or P
    once step I is exact under the lock for the running code (a failed one is (z) and stops everything; one that
    differs is an error of the path); a part-B row while the stop rule has not stopped part B."""
    wave = str(row.get('wave', ''))
    if wave == 'I':
        return False, 'step I is made by --part identity'
    if wave not in LANE_WAVES:
        return False, f'wave {wave!r} is not a lane\'s'
    st = identity_state(lock)
    if st != 'exact':
        return False, f'step I is {st}'
    if wave == 'B':
        s = b_state(rt)
        if s['stopped']:
            return False, (f"part B stopped: the hold failed on {s['n_failed']} of its first {B_FIRST} reads, more than "
                           f"{B_MAX_FAILED}; the bar is not readable at 3 s")
    return True, ''


def lock_z(lock: Mapping, base: str) -> Dict[str, float]:
    """A part-P base's coordinates as this experiment's lock records them (E181's lock's, checked at the lock)."""
    return {k: float(v) for k, v in lock['part_p']['z'][base].items()}


def ctx_of(lock: Mapping, digest: str) -> 'P.Ctx':
    return P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label=LABEL,
                 code_digest=str(digest))


def _line(tag: str, out: Mapping) -> str:
    bound = ' (at a bound)' if P._truthy(out.get('at_bound_thr')) or P._truthy(out.get('at_bound_apl')) else ''
    return (f"{LABEL} {tag}: {float(out['seconds']):.0f} s, peak {out['peak_rss_gb']} GB, rate on "
            f"{float(out['rate_on']):.4f} / off {float(out['rate_off']):.4f}, hold x{float(out['thr_factor']):.4g} / "
            f"x{float(out['apl_factor']):.4g} in {int(out['hold_n_sims'])} simulations{bound}"
            f"{', the hold fails' if hold_fails(out) else ''}, {_now()}")


def read(row: Mapping, lane: str, lock: Mapping, ctx: 'P.Ctx', reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One listed read, refused unless ready (`row_ready`), claimed by mkdir of results/.../claims/<tag>/ (E134's
    `claim`: claim.json with the host, lane, pid and time; None if done or claimed elsewhere; released on failure):
    part B by `simulate_fly` and `save_fly_read`; part P by E181's `read` of its arm at the lock's coordinates, with
    this experiment's folders. Prints its completion line."""
    from experiments import E134_population_baseline as B
    from experiments import E177_bouton_depletion_pulses as D
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    wave = str(row['wave'])
    if wave == 'P':
        spec = E181.parse_spec(str(row['arm']))
        pt = P.ReadPt(str(row['arm']), str(row['panel']), str(row['wiring']))
        said: List[str] = []
        out = E181.read(spec, pt, lane, ctx, lock_z(lock, spec.base), reclaim=reclaim, done=done, log=said.append)
        if out is None:
            log(f'{LABEL} {tag}: claimed by another process, skipped')
            return None
        log(_line(tag, out))
        return out
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{LABEL} {tag}: claimed by another process, skipped')
        return None
    try:
        D.check_memory()
        rr = simulate_fly(str(row['fly']), str(row['wiring']), float(row['pulse']), label=f'{LABEL} {tag}')
        out = save_fly_read(row, rr, lane, ctx)
        log(_line(tag, out))
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=ctx.root)
        raise


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              panels: Optional[Sequence[str]] = None, log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `waves`, default B and P, and `panels` where
    given), by claims, skipping what is done, claimed elsewhere or not ready, under the committed lock and step I exact
    for the code the lane runs (a failed step I stops the lane: (z)). The list is read again at each read; the lane
    ends when none is left to it. After a read, once the memory passes `max_rss_gb`, the process exits with
    EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    state = lane_code_state()
    st = identity_state(lock, state['digest'])
    if st == 'failed':
        raise RuntimeError(f"{LABEL}'s step I failed (outcome (z)); no read runs")
    if st == 'differs':
        raise RuntimeError(f"{LABEL}'s step I differs beyond its gate (an error of the path, not (z)); no read runs")
    if st != 'exact':
        log(f'{LABEL} lane {lane}: step I is not recorded exact under this lock for the code state '
            f"{str(state['digest'])[:12]}; no read runs yet")
        return 0
    ctx = ctx_of(lock, state['digest'])
    waves = list(waves or LANE_WAVES)
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        check_listed(rl, lock)
        rl = rl[rl['wave'].isin(waves)]
        if panels:
            rl = rl[rl['panel'].isin(list(panels))]
        rt = reads_table()
        done = set(rt['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock, rt)[0]]
        if not todo:
            if rows:
                log(f'{LABEL} lane {lane}: {len(rows)} listed reads not ready here ({row_ready(rows[0], lock, rt)[1]})')
            break
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, ctx, reclaim, done, log)
        if out is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'{LABEL} lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'{LABEL} lane {lane}: {n} reads made, {_now()}')
    return n


def part_plan(log=print) -> pd.DataFrame:
    """Lists the lock's planned rows (no simulation), in its order: step I, part B, part P; a lane takes no row of B
    or P before step I is exact (`row_ready`)."""
    lock = require_lock()
    rows = [dict(r) for r in (lock.get('reads') or {}).get('planned') or []]
    rl = append_reads(rows, int(lock.get('budget', BUDGET)))
    check_listed(rl, lock)
    log(f'{LABEL} plan: {len(rl)} rows listed ({rl.groupby("wave").size().to_dict()}) of the budget '
        f'{lock.get("budget", BUDGET)}')
    return rl


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open; step I's from its record), and the counts by wave and
    state."""
    rl = read_list()
    rt = reads_table()
    done = set(rt['tag'].astype(str)) if len(rt) else set()
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    if len(rl):
        log(rl.groupby(['wave', 'panel', 'state']).size().to_string())
        log(f'{len(rl)} rows listed of the budget {BUDGET}; part B: {b_state(rt)}')
    else:
        log(f'{LABEL}: no reads listed')
    return rl


# ---------------------------------------------------------------------------
# the score's pure functions

def bar_of(values: Mapping[str, float], fails: Mapping[str, bool], tags: Sequence[str], stop: Mapping) -> dict:
    """The bar at 3 s (pure): the SD (ddof 1) of megamat's stage error against the held-out half (`values`, by tag)
    over the reads of `tags` (part B's 36) whose hold held, as E147's 0.063 was read over its held model flies.
    'readable' False with the stop rule's stop ("not readable at 3 s") or under two held reads; None while a read is
    missing; True with the bar, the number read and the unheld reads named."""
    tags = list(tags)
    if stop.get('stopped'):
        return dict(readable=False, bar=None, why=(f"not readable at 3 s: the hold failed on {stop.get('n_failed')} of "
                                                   f"part B's first {stop.get('n_first')} reads, more than "
                                                   f"{stop.get('max_failed')}"), stop=dict(stop))
    missing = [t for t in tags if t not in fails]
    if missing:
        return dict(readable=None, bar=None, n_done=len(tags) - len(missing), missing=missing,
                    why=f'{len(missing)} of part B\'s {len(tags)} reads not done')
    held = [t for t in tags if not fails[t]]
    unread = [t for t in held if t not in values or values[t] is None or not np.isfinite(float(values[t]))]
    if unread:
        return dict(readable=None, bar=None, missing=unread, why=f'{len(unread)} held reads not scored')
    v = np.asarray([float(values[t]) for t in held], dtype=float)
    if len(v) < 2:
        return dict(readable=False, bar=None, why=f'{len(v)} held reads', unheld=[t for t in tags if fails[t]])
    return dict(readable=True, bar=float(np.std(v, ddof=1)), n=int(len(v)), n_unheld=len(tags) - len(held),
                unheld=[t for t in tags if fails[t]], mean=float(v.mean()), min=float(v.min()), max=float(v.max()))


def abc_of(bar: float, thresholds: Sequence[float] = THRESHOLDS) -> str:
    """(a) the bar 0.070 or less, (b) over 0.070 and at most 0.094, (c) over 0.094 (pure; the entry's thresholds)."""
    lo, hi = float(thresholds[0]), float(thresholds[1])
    b = float(bar)
    return 'a' if b <= lo else 'b' if b <= hi else 'c'


def falls_beyond(changes: Mapping[str, float], bar: Optional[float]) -> Dict[str, Optional[bool]]:
    """Per fall on record (its change from the fitted model at the flies' pulses), whether it lies beyond `bar`
    (change < -bar; pure); None without a bar."""
    return {k: (None if bar is None or v is None else bool(float(v) < -float(bar))) for k, v in changes.items()}


def abc_near_tie(letter: Optional[str], beyond: Mapping[str, Optional[bool]], falls: Sequence[str] = FALLS) -> List[str]:
    """Where the letter's words and the exact falls disagree (pure): (a) says all three falls are beyond the bar, (b)
    only the depletion at 0.03, (c) none; each fall whose exact value says otherwise is named (a bar between a fall's
    exact value and its rounded threshold)."""
    if letter is None:
        return []
    want = {'a': {f: True for f in falls}, 'b': {f: f == 'dep0.03' for f in falls}, 'c': {f: False for f in falls}}
    return [f for f in falls if beyond.get(f) is not None and bool(beyond[f]) != want[letter][f]]


def classes_at_bars(raw: Mapping, bars: Mapping[str, Optional[float]]) -> Dict[str, dict]:
    """E181's `apply_bar` of one E139 class (before any bar) at each named bar (pure); a bar not read is left out."""
    if not raw or raw.get('status') != 'read':
        return {k: dict(raw or {}, bar=b) for k, b in bars.items()}
    return {k: E181.apply_bar(raw, float(b)) for k, b in bars.items() if b is not None}


def adds_at(adds: Mapping, bar: Optional[float]) -> dict:
    """"Adds to the fitted model" (E178's `adds_to_fitted`) read at another bar (pure): the change from the fitted model
    under -`bar` and beyond two standard errors."""
    if not adds or adds.get('status') != 'read' or bar is None:
        return dict(status=(adds or {}).get('status', P.NOT_READ), adds=None, bar=bar)
    change = float(adds['change'])
    under, se_ok = bool(change < -float(bar)), bool(adds.get('improves'))
    return dict(status='read', bar=float(bar), change=change, se=adds.get('se'), under_bar=under, beyond_se=se_ok,
                adds=bool(under and se_ok), near_tie=bool(under != se_ok))


def p_outcomes(rec: Mapping, complete: bool) -> dict:
    """(d) and (e) from the arm's E181 record (pure): (d) its class against the family with E181's bar of record is
    'holds', (e) it is 'megamat only'; None until part P's reads are all done and the class is read; 'no class: a hold
    fails' named."""
    if not complete:
        return dict(d=None, e=None, cls=None, why="part P's reads are not all done")
    if (rec or {}).get('status') == P.HOLD_FAILS:
        return dict(d=False, e=False, cls=P.HOLD_FAILS, why=f"a hold fails: {rec.get('reads')}")
    e = (rec or {}).get('e139') or {}
    if (rec or {}).get('status') != 'read' or e.get('status') != 'read':
        return dict(d=None, e=None, cls=None, why='the class is not read')
    cls = e.get('cls')
    return dict(d=cls == 'holds', e=cls == 'megamat only', cls=cls, panel_worse=e.get('panel_worse'),
                stage_worse=e.get('stage_worse'), guard_worse=e.get('guard_worse'),
                panels_read=bool(rec.get('panels_read')))


def is_flag(x) -> bool:
    """Whether a realism_flag cell holds a flag (pure)."""
    return isinstance(x, str) and bool(x) and x not in ('nan', 'None', 'False', '')


def outcome_letters(identity: str, bar: Mapping, p: Mapping, flags: Mapping[str, object],
                    apl16_tags: Sequence[str], thresholds: Sequence[float] = THRESHOLDS,
                    changes: Optional[Mapping[str, float]] = None) -> dict:
    """The outcomes (pure): the first of (z), (a), (b), (c): (z) where step I failed or the bar is not readable at 3 s;
    else (a), (b) or (c) by the bar against the thresholds once it is read (None before); beside, (d) and (e)
    (`p_outcomes`), and (f): a realism flag on one of part P's APL16 reads (`flags`, by tag; None until all of
    `apl16_tags` are read). With the falls on record (`changes`), which lie beyond the bar and the near-ties."""
    if identity == 'failed':
        first, why = 'z', 'an identity of step I fails'
    elif bar.get('readable') is False:
        first, why = 'z', str(bar.get('why'))
    elif identity != 'exact':
        first, why = None, f'step I is {identity}'
    elif bar.get('readable') is None:
        first, why = None, str(bar.get('why'))
    else:
        first = abc_of(float(bar['bar']), thresholds)
        why = f"the bar at 3 s is {float(bar['bar']):.4f} (thresholds {thresholds[0]} and {thresholds[1]})"
    if all(t in flags for t in apl16_tags):
        f = bool(any(is_flag(flags[t]) for t in apl16_tags))
    else:
        f = None
    beyond = falls_beyond(changes or {}, bar.get('bar') if bar.get('readable') else None)
    return dict(first=first, why=why, d=p.get('d'), e=p.get('e'), f=f,
                flagged=[t for t in apl16_tags if is_flag(flags.get(t))],
                falls_beyond_bar=beyond, near_ties=abc_near_tie(first if first in ('a', 'b', 'c') else None, beyond))


# ---------------------------------------------------------------------------
# the score's readings (no simulation)

def b_values(rt: pd.DataFrame, log=print) -> pd.DataFrame:
    """Part B's model flies read as E147 read its own (no simulation): every done part-B read whose hold held
    (`hold_fails`), loaded with its windows of record (`load_run`), read by E147's `read_sides_multi` on E136's loss
    stages against all the flies and E136's held-out half (E134's default readings, seed index the wiring's) and valued
    by E147's `megamat_values` (strength by odor: per model fly megamat's stage error 'stage', each stage's error, the
    error after the PN dendrites and each stage's error on every view). Rows: tag, wiring, fly, reading ('all' or
    'held'), quantity, value."""
    from experiments import E147_megamat_input_flies as A147
    rows = {r['tag']: r for r in b_rows()}
    fails = holds_of(rt, list(rows))
    runs = {t: (rows[t]['wiring'], rows[t]['fly'], (lambda t=t: load_run(t))) for t in rows if t in fails
            and not fails[t]}
    if not runs:
        return pd.DataFrame(columns=['tag', 'wiring', 'fly', 'reading', 'quantity', 'value'])
    t0 = time.time()
    sides = A147.read_sides_multi(runs, A147.LOSS_STAGES, PANEL, (None, B_READING), ('on',))
    out = []
    for h in (None, B_READING):
        sd = {k[0]: v for k, v in sides[h].items()}
        for q, s in A147.megamat_values(sd).items():
            for (w, f), x in s.items():
                out.append(dict(tag=b_tag(str(f), str(w)), wiring=str(w), fly=str(f),
                                reading='all' if h is None else h, quantity=q, value=float(x)))
    log(f'{LABEL} score: part B read, {len(runs)} model flies ({time.time() - t0:.0f} s)')
    return pd.DataFrame(out)


def b_spreads(vals: pd.DataFrame, fails: Mapping[str, bool]) -> dict:
    """The SD (ddof 1) over the held model flies of every quantity at each reading (pure on `b_values`' rows), with
    their mean: the bar's 'stage' at 'held' beside every stage's and the reading against all the flies."""
    out: Dict[str, dict] = {}
    if not len(vals):
        return out
    v = vals[[not fails.get(t, True) for t in vals['tag']]]
    for (rd, q), g in v.groupby(['reading', 'quantity']):
        x = g['value'].to_numpy(dtype=float)
        out.setdefault(str(rd), {})[str(q)] = dict(sd=float(np.std(x, ddof=1)) if len(x) > 1 else None,
                                                   mean=float(x.mean()), n=int(len(x)))
    return out


def arm_variant_name(arm: str = ACCOM_ARM) -> str:
    """The name part P's arm is registered under with E136's score functions: 'E198:<arm>@record'."""
    return f'{LABEL}:{arm}@{P.RECORD}'


def load_arm_run(pt, claw_after: bool = False):
    """The run of the registered arm's point for E136's score functions: this experiment's read (part P), else E181's
    (its step 1 on T), as saved (E175's `load_read_run` without the other windows); None if absent."""
    arm = str(pt.arm)[len(f'{LABEL}:'):-len(f'@{P.RECORD}')]
    tag = P.read_tag(P.ReadPt(arm, pt.panel, pt.wiring))
    return load_run(tag, read_dirs() + list(E181.read_dirs()))


def arm_values(F, S: dict, name: str, stages: Sequence[str], log=print) -> None:
    """E181's `pulse_values`' readings of one registered name added to `S` in place (its per-name loop): the megamat
    values against each half ('halves', 'mega'), on every view ('guard'), the held-out panels ('pv', 'g_pv'), the APL16
    rows and flags."""
    halves = {}
    for half in E181.HALVES:
        sc, ws = E181.score_on(F, name, stages, half)
        if sc is not None:
            halves[half or 'all'] = dict(values=F.megamat_values(sc, stages, ws), wirings=list(ws),
                                         common=E181.common_of(sc, stages))
    S['halves'][name] = halves
    S['mega'][name] = (halves.get('held') or {}).get('values')
    sc, ws = E181.score_on(F, name, stages, 'held', views=None)
    S['guard'][name] = F.megamat_values(sc, stages, ws) if sc is not None else None
    p = F.score_panels(name)
    S['pv'][name] = F.panel_values(p, name) if len(p) else {k: {} for k in F.SCORED_PANELS}
    gp = F.score_panels(name, views=None)
    S['g_pv'][name] = F.panel_values(gp, name) if len(gp) else {k: {} for k in F.SCORED_PANELS}
    r = F.apl16_rows(name)
    S['flags'][name] = F.realism_of(r)
    S.setdefault('arm_rows', {})[name] = dict(panels=p, apl16=r)
    log(f'{LABEL} score: {name} read')


def record_changes(mega: Optional[Mapping], fitted: Optional[Mapping], wirings: Sequence[str] = T_WIRINGS
                   ) -> Optional[float]:
    """Megamat's stage error's change from the fitted model, T's mean (pure; None while a wiring is missing)."""
    a, b = E181._t_mean(mega or {}, 'stage', wirings), E181._t_mean(fitted or {}, 'stage', wirings)
    return None if a is None or b is None else float(a - b)


def apl16_effect_rows(F, name: str, log=print) -> pd.DataFrame:
    """Every APL16 read of the registered arm (E136's `apl16_rows`: E67's `full_row`, the APL-effect statistics, the
    four bands with the flag and the largest counts), with E139's calibrated `apl_effect_parts` (prefixed cal_) and
    the read's source (this experiment's part P, or E181's step 1); a 'Realism flag:' line for every flagged read."""
    from experiments import E139_normalization_ladder as E139
    rows = F.apl16_rows(name)
    if not len(rows):
        return rows
    rows = rows.copy()
    mine = set(r['tag'] for r in p_rows() if r['panel'] == APL16)
    tags, src, cal = [], [], []
    for r in rows.itertuples():
        tag = P.read_tag(P.ReadPt(ACCOM_ARM, APL16, str(r.wiring)))
        tags.append(tag)
        src.append(LABEL if tag in mine else E181_RESULTS)
        run = F.load_read(F.ReadPoint(name, APL16, str(r.wiring), None))
        try:
            cal.append({f'cal_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(run)).items()})
        except Exception as e:      # a reading beside; the row says what it could not read
            cal.append(dict(cal_failed=f'{type(e).__name__}: {e}'[:300]))
        del run
    rows['tag'], rows['source'] = tags, src
    rows = pd.concat([rows.reset_index(drop=True), pd.DataFrame(cal)], axis=1)
    rows['concentrations'] = H.APPROX_CONC_NOTE
    for r in rows.to_dict('records'):
        if is_flag(r.get('realism_flag')):
            log(f"Realism flag: {LABEL} {r['tag']} on the APL16 input ({r['source']}): {r['realism_flag']}")
    return rows


def part_score(log=print) -> dict:
    """The score (no simulation): step I's state for every code digest among the reads; part B's model flies and the bar
    at 3 s (`b_values`, `bar_of`) with every stage's spread and the stop rule; part P: E181's record of the arm
    (`E181.arm_record`, references and spreads by E181's `pulse_values`) with its reads on T E181's and on S and the
    panels this experiment's, its class at 0.030 of record and beside at 0.063 and at the bar at 3 s, "adds" likewise,
    the APL16 rows with the bands and the APL-effect statistics; the record's falls beyond each bar; the outcomes.
    Writes score.json, score_b.csv, score_megamat.csv, score_panels.csv, score_apl16.csv and score_classes.csv."""
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as E178
    t0 = time.time()
    lock = require_lock(check_git=False)
    rt = reads_table()
    digests = sorted(set(rt['code_digest'].dropna().astype(str))) if len(rt) and 'code_digest' in rt else []
    ident = {d: identity_state(lock, d) for d in digests}
    ident_now = combine_states(ident) if digests else identity_state(lock)
    # part B
    btags = [r['tag'] for r in b_rows()]
    fails_b = holds_of(rt, btags)
    stop = b_stop(fails_b, b_first_tags())
    bv = b_values(rt, log)
    if len(bv):
        _write_csv(bv, 'score_b.csv')
    held_vals = {str(r['tag']): float(r['value']) for r in bv.to_dict('records')
                 if r['reading'] == B_READING and r['quantity'] == 'stage'} if len(bv) else {}
    bar = bar_of(held_vals, fails_b, btags, stop)
    spreads_b = b_spreads(bv, fails_b)
    bar_3s = bar.get('bar') if bar.get('readable') else None
    bars = {'of record (0.030)': BAR_OF_RECORD_3S, 'half-second (0.063)': BAR_HALF_SECOND, 'at 3 s': bar_3s}
    # part P (E181's record of the arm, with its references)
    lock181 = E181.require_lock(check=False)
    level = float(lock181['classes']['bound_level'])
    reads181 = E181.reads_table()
    refr = E181.reference_reads()
    allreads = pd.concat([x for x in (refr, reads181, rt) if len(x)], ignore_index=True, sort=False) \
        if len(rt) or len(reads181) or len(refr) else pd.DataFrame(columns=['tag'])
    have = set(allreads.tag.astype(str)) if len(allreads) else set()
    failed = set(P.failed_tags(P.failed_holds(allreads)))
    name = arm_variant_name()
    with P.e136() as F:
        F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable')
        stages = tuple(F.LOSS_STAGES)
        E181.register_references(F)
        F.register_variant(name, load_arm_run)
        try:
            S = E181.pulse_values(F, 'flies', [], stages, log)
            S['arm_names'] = {ACCOM_ARM: name}
            arm_values(F, S, name, stages, log)
            rec = E181.arm_record(F, ACCOM_SPEC, stages, S, have, failed, level, allreads)
            fam = S['refs'][E181.FAMILY]
            guard = dict(arm=S['guard'].get(name), family=S['guard'].get(fam), arm_panels=S['g_pv'].get(name),
                         family_panels=S['g_pv'].get(fam), spreads=S['g_spreads'])
            raw = D.e139_class(F, name, stages, S['mega'].get(name), S['mega'].get(fam), S['pv'].get(name),
                               S['pv'].get(fam), S['spreads'], S['flags'].get(name, {}), S['flags'].get(fam, {}),
                               guard)
            at_bars = classes_at_bars(raw, bars)
            fit = S['refs'][E181.FITTED]
            adds = E178.adds_to_fitted(S['mega'][name], S['mega'][fit], S['spreads']['stage'], T_WIRINGS) \
                if S['mega'].get(name) and S['mega'].get(fit) else dict(status=P.NOT_READ, adds=False)
            adds_bars = {k: adds_at(adds, b) for k, b in bars.items()}
            a16 = apl16_effect_rows(F, name, log)
            mrows = [r for r in E181.megamat_rows('flies', S)]
            prows = [x for x in [S['arm_rows'][name]['panels']] if len(x)]
        finally:
            F.VARIANT_LOADERS.pop(name, None)
    _write_csv(pd.DataFrame(mrows), 'score_megamat.csv')
    if prows:
        _write_csv(pd.concat(prows, ignore_index=True, sort=False), 'score_panels.csv')
    if len(a16):
        _write_csv(a16, 'score_apl16.csv')
    ptags = [r['tag'] for r in p_rows()]
    p_done = all(t in have for t in ptags)
    p_failed = [t for t in ptags if t in failed]
    po = p_outcomes(rec, p_done)
    a16_mine = [r['tag'] for r in p_rows() if r['panel'] == APL16]
    flags = {str(r['tag']): r.get('realism_flag') for r in a16.to_dict('records')} if len(a16) else {}
    flags = {t: ('' if v is None or (isinstance(v, float) and not np.isfinite(v)) else v) for t, v in flags.items()}
    flags = {t: v for t, v in flags.items() if t in have}
    rec_changes = (lock.get('record') or {}).get('changes') or {}
    letters = outcome_letters(ident_now, bar, po, flags, a16_mine, THRESHOLDS,
                              {k: rec_changes.get(k) for k in FALLS})
    falls_all = {bk: falls_beyond({k: rec_changes.get(k) for k in ('cell',) + FALLS}, b) for bk, b in bars.items()}
    accom_now = record_changes(S['mega'].get(name), S['mega'].get(S['refs'][E181.FITTED]))
    spread_check = {k: (float(S['spreads'].get(k, np.nan)), float(v)) for k, v in
                    ((lock.get('bars') or {}).get('spreads_e181') or {}).items()}
    out = dict(experiment=EXPERIMENT, time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits(),
               n_reads=int(len(rt)), identity=ident_now, identity_by_digest=ident, stages=list(stages),
               part_b=dict(stop=stop, bar=bar, spreads=spreads_b, n_unheld=sum(1 for v in fails_b.values() if v),
                           reading=B_READING, half_second_bar=BAR_HALF_SECOND,
                           e147_half_second=(lock.get('step0') or {}).get('e147')),
               bars=bars, thresholds=list(THRESHOLDS),
               part_p=dict(arm=ACCOM_ARM, name=name, record=rec, class_of_record=(rec.get('e139') or {}).get('cls'),
                           classes_at_bars=at_bars, adds_at_bars=adds_bars, outcomes=po, n_done=sum(t in have
                                                                                                   for t in ptags),
                           failed_holds=p_failed, change_from_fitted_T=accom_now, spreads=S['spreads'],
                           spreads_against_lock=spread_check, g_spreads=S['g_spreads'], refs=S['refs']),
               falls_beyond=falls_all, letters=letters, realism_flags=letters['flagged'],
               concentrations=H.APPROX_CONC_NOTE, seconds=round(time.time() - t0, 1))
    _write_json(out_dir() / 'score.json', _js(_str_keys(out)))
    crows = [dict(bar=k, bar_value=b, cls=(c or {}).get('cls'), improves=(c or {}).get('improves'),
                  under_bar=(c or {}).get('under_bar'), adds=(adds_bars.get(k) or {}).get('adds'))
             for k, b in bars.items() for c in [at_bars.get(k)]]
    _write_csv(pd.DataFrame(crows), 'score_classes.csv')
    log(f"{LABEL} score: first letter {letters['first']} ({letters['why']}); (d) {letters['d']}, (e) {letters['e']}, "
        f"(f) {letters['f']}; the bar at 3 s {bar.get('bar')}; the arm's class of record "
        f"{out['part_p']['class_of_record']}; {len(letters['flagged'])} realism flag(s); {out['seconds']:.0f} s")
    return out


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_COLUMNS: Tuple[str, ...] = tuple(E181.VARIANT_COLUMNS)


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), the wave, the panel and wiring, part B's input fly and
    E147's tag of the same model fly, part P's base and bound, and VARIANT_COLUMNS from the run's run.json (E175's
    `run_params`) and the tag's row in the reads. A run with no row in the reads or the list is refused (no
    simulation)."""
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
        frun = P.run_params(d)
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, wave=lr['wave'], panel=pt.panel, wiring=pt.wiring,
                 part='read', subdir='read', reading=d.get('reading', 'read'), model=d.get('model'))
        if lr['wave'] == 'B':
            r.update(base=B_SETTING, setting=B_SETTING, fly=lr['fly'], start=d.get('start'),
                     input_deviation=d.get('input_variant'), e147_tag=d.get('e147_tag'),
                     kind="the unrefitted family with input fly's own ORN input (E147's), at megamat's 3 s pulse")
        else:
            s = E181.parse_spec(pt.arm)
            r.update(base=s.base, depletion=s.depletion, bound=s.bound,
                     kind=f"{s.description()}; E181's step 2 panel read")
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the list: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# step 0 and the lock

def record_values(mega: pd.DataFrame, panels: pd.DataFrame, classes: Mapping) -> dict:
    """The record at the flies' pulses from E181's saved score (pure on its tables): per name of RECORD_NAMES megamat's
    stage error, T's mean against the held-out half on the measure (score_megamat.csv); each fall's change from the
    fitted model; the standard error of "adds" (classes.json, the accommodation arm's); E181's spreads at the flies'
    pulses; the control mixtures (cmix, APL on, strength) T's mean at the depletion at 0.03 and the family."""
    x = mega[(mega['pulse'] == 'flies') & (mega['half'] == 'held') & (mega['views'] == 'measure')
             & mega['wiring'].isin(T_WIRINGS)]
    vals = {k: float(x[x['name'] == n]['stage'].mean()) if (x['name'] == n).sum() == len(T_WIRINGS) else None
            for k, n in RECORD_NAMES.items()}
    changes = {k: (None if vals[k] is None or vals['fitted'] is None else float(vals[k] - vals['fitted']))
               for k in ('cell',) + FALLS}
    flies = classes.get('classes', {}).get('flies', {})
    adds = (flies.get(ACCOM_ARM) or {}).get('adds') or {}
    c = panels[(panels['input'] == 'mixtures') & (panels['panel'] == 'cmix') & (panels['condition'] == 'on')
               & (panels['views'] == 'strength') & panels['wiring'].isin(T_WIRINGS)] if len(panels) else panels
    cm = {k: float(c[c['arm'] == RECORD_NAMES[k]]['error'].mean()) if len(c) else None for k in ('dep0.03', 'family')}
    sp = (classes.get('spreads') or {}).get('flies') or {}
    return dict(values=vals, changes=changes, se=adds.get('se'), spreads=dict(sp),
                g_spreads=dict((classes.get('g_spreads') or {}).get('flies') or {}),
                cmix=cm, accom_class=((flies.get(ACCOM_ARM) or {}).get('e139') or {}).get('cls'),
                accom_adds=adds.get('adds'), accom_panels_read=(flies.get(ACCOM_ARM) or {}).get('panels_read'),
                bars=dict(classes.get('bars') or E181.BARS), names=dict(RECORD_NAMES))


def quoted_check(rec: Mapping, flies: Optional[float], e147_bar: Optional[float],
                 quoted: Mapping[str, float] = QUOTED, tol: float = QUOTED_TOL) -> List[dict]:
    """The entry's quoted numbers against the saved record (pure): per item the entry's value, the saved one, their
    difference and whether it is within `tol` (the entry rounds to 3 decimals)."""
    saved = dict(rec['values'])
    saved.update({f'change {k}': v for k, v in rec['changes'].items()})
    saved.update({'se': rec.get('se'), 'flies': flies, 'bar of record': BAR_OF_RECORD_3S,
                  'cmix dep0.03': rec['cmix'].get('dep0.03'), 'cmix family': rec['cmix'].get('family'),
                  'cmix spread': rec['spreads'].get('mixtures/cmix/on'), 'e147 bar': e147_bar})
    rows = []
    for k, q in quoted.items():
        v = saved.get(k)
        d = None if v is None else float(v) - float(q)
        rows.append(dict(item=k, entry=float(q), saved=None if v is None else float(v), diff=d,
                         ok=bool(d is not None and abs(d) <= tol)))
    return rows


def e147_bar_record(table: pd.DataFrame) -> dict:
    """E147's 0.063 read again from its saved per-model-fly table (score_model_flies.csv, pure): the family's model
    flies on megamat on T, megamat's stage error against the held-out half, SD (ddof 1) by `bar_of`; beside, the same
    against all the flies and every stage's spread."""
    x = table[(table['population'] == 'family/megamat') & table['wiring'].isin(T_WIRINGS)]
    out = {}
    for rd in ('held', 'all'):
        y = x[x['reading'] == rd]
        st = y[y['quantity'] == 'stage']
        vals = {b_tag(str(r['fly']), str(r['wiring'])): float(r['value']) for r in st.to_dict('records')}
        tags = [r['tag'] for r in b_rows()]
        b = bar_of(vals, {t: False for t in vals}, tags, dict(stopped=False))
        out[rd] = dict(bar=b.get('bar'), n=b.get('n'), mean=b.get('mean'),
                       stages={q: float(g['value'].std(ddof=1)) for q, g in y.groupby('quantity')
                               if q in ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma', 'downstream')})
    return out


def step0_record(log=print) -> dict:
    """Step 0 (no simulation): the record from E181's saved score (`record_values`), the flies' yardstick (E181's
    step0.json), E147's bar read again (`e147_bar_record`), the entry's quoted numbers against them (`quoted_check`)
    and E181's class of record of the accommodation arm."""
    d181 = _results(E181_RESULTS)
    d147 = _results(E147_RESULTS)
    fresh(d181, d147)
    classes = _read_json(d181 / 'classes.json')
    mega = pd.read_csv(d181 / 'score_megamat.csv')
    panels = pd.read_csv(d181 / 'score_panels.csv')
    rec = record_values(mega, panels, classes)
    flies = ((_read_json(d181 / 'step0.json').get('flies') or {}).get('stage'))
    e147 = e147_bar_record(pd.read_csv(d147 / 'score_model_flies.csv'))
    qc = quoted_check(rec, flies, (e147.get('held') or {}).get('bar'))
    for r in qc:
        if not r['ok']:
            log(f"{LABEL} step 0: the entry's {r['item']} {r['entry']} differs from the saved {r['saved']}")
    files = {f'e181 {n}': dict(path=str(d181 / n), sha256=_sha256_file(d181 / n))
             for n in ('classes.json', 'score_megamat.csv', 'score_panels.csv', 'step0.json', 'lock.json')}
    files['e147 score_model_flies.csv'] = dict(path=str(d147 / 'score_model_flies.csv'),
                                               sha256=_sha256_file(d147 / 'score_model_flies.csv'))
    log(f"{LABEL} step 0: the record {({k: round(v, 4) for k, v in rec['values'].items() if v is not None})}; E147's "
        f"bar read again {e147['held']['bar']:.4f}; {sum(r['ok'] for r in qc)} of {len(qc)} quoted numbers agree")
    return _js(dict(record=rec, flies=flies, e147=e147, quoted=qc, quoted_ok=all(r['ok'] for r in qc), files=files,
                    flies_source="E181's step0.json 'flies' (E136's yardstick: the fit half as the prediction of the "
                                 "held-out half)"))


DEFINITIONS: Dict[str, str] = {
    'part_b': ("the unrefitted family with each of megamat's nine ORN flies' own input (E147's input_fly, the "
               "reproducible deviation; E147's tables), held as E147 held its model flies (E147_reads' "
               "hold_with_input: the hold from the wiring's fit to E134's held targets) with megamat's 3 s pulse's "
               "timing passed through (E175's timing_kws, added last as E136's hold_at adds its extra_kws), built "
               "again and run by E175's run_conditions (every window, the spike times), on T's four wirings, P3 and "
               "P4 first: 36 reads"),
    'bar': ("the SD (ddof 1) over part B's held model flies of megamat's stage error against E136's held-out half, "
            "strength by odor, read by E147's read_sides_multi and megamat_values on each run's windows of record (the "
            "boutons and claws 0.5 to 3 s, the PN dendrites the lab's window, the somata the counts), as E147's 0.063 "
            "was read over its 36 model flies on T at the half-second pulse; the wiring rule of 2026-12-20 is for maps "
            "and fits, and the bar is defined on T's 36, so it is read on them"),
    'stop_rule': ("a hold that fails (at a bound, or a response rate more than 0.5 % from its target: E175's "
                  "failed_holds rule) on more than 6 of part B's first 18 reads (P3's and P4's) stops part B there; "
                  "the bar is then 'not readable at 3 s'"),
    'part_p': ("E181's arm BK-a3141-g1-a500t (threshold accommodation at E176's a500t, k 5.42 over 0.5 s, at E174's "
               "cell BK_a3141_g1), unchanged, by E181's step 2 (planned_reads('step2', [arm]), E181's read with this "
               "experiment's folders, the cell's coordinates of E181's lock): megamat at 3 s and the APL16 input at "
               "2 s on the four S wirings, validation2 and the mixtures at 3 s on all eight: 24 reads"),
    'identities': ("step I (IDENTITIES): 'e147', 'e181', and beside them 'e181apl16' and 'e181v2'; " + IDENTITY_GATE),
    'classes': ("E181's (E181's arm_record: E139's class against the family at the flies' pulse with the bar 0.030, "
                "'adds' against the fitted model, 'free' and 'bounds the late firing' against the cell, 'takes back "
                "the somata's cost'), with the family and the fitted model as references; the classes at 0.063 and at "
                "the bar at 3 s written beside (E181's apply_bar of the same E139 class; 'adds' likewise); no class of "
                "record changes"),
    'budget': '68 reads at most, step I\'s included; 64 planned (4 + 36 + 24)',
    'gate': "strength by odor alone; nothing is chosen, no base is named, and no class of record changes",
}
OUTCOMES: Dict[str, str] = {
    'rule': '(a) to (c) are one of three, (z) before them; (d), (e) and (f) beside',
    'z': 'An identity fails, or the bar is not readable (1 in 10).',
    'a': 'The bar at 3 s is 0.070 or less: all three falls are beyond it (1 in 3).',
    'b': 'Between 0.070 and 0.094: only the depletion at 0.03 is (1 in 3).',
    'c': 'Over 0.094: none is (1 in 3).',
    'd': 'Accommodation at 3141 holds at its panels (1 in 8).',
    'e': 'It is megamat only (3 in 4).',
    'f': 'A realism flag on an APL16 read (1 in 6).',
}
CLOSES: Tuple[str, ...] = (
    "With (d), and its fall beyond the bar: the record then holds a fall beyond megamat's bar at the flies' pulses that "
    "keeps the panels. It goes to Tom and Yang with the pulse decision, with what is hard to defend in it. No base is "
    "named.",
    "With (e): every fall beyond megamat's half-second bar on record at the flies' pulses is megamat only. Stated beside "
    "the pulse decision.",
    "Either way the chance of a stage fit at the flies' pulses is estimated again by the next planner, with the bar "
    "known. That fit is not in this entry.")
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read at 2 s, with any flag posted as 'Realism flag:'; the APL-effect statistics for "
    "every APL16 read (E67's full_row, E139's calibrated parts), gating nothing.",
    "Those reads involve paa, euc and -aPine at stand-in ORN concentrations (the ORN data within 1 log10 unit of the "
    "flies' concentrations); megamat's do not.",
    "Hard to defend, named in advance: accommodation at a strength of 5.42, and an antennal lobe with next to no "
    "lateral term at 3141.",
    "Megamat's response rate is held at its operating point in every read (E134's held targets).")
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='b_path', point="'by E147's tables and hold, at megamat's 3 s pulse by E175's runner'",
         chosen=("E147's hold (hold_with_input's steps, `hold_fly`) with the pulse's timing added to the model's kwargs "
                 "last, as E136's hold_at adds extra_kws; E134's build_family and E175's run_conditions; neither "
                 "module is changed"),
         why=("E175's simulate_read holds the panel's input from the held megamat point; E147's hold_with_input takes "
              "no kwargs beside the arm's; step I's 'e147' shows the composed path returns E147's run at 0.5 s")),
    dict(id='identities_beside', point="'add up to two more if the entry or the reused code suggests them'",
         chosen=("'e181apl16' (the arm on the APL16 input at 2 s, E181's step 1) and 'e181v2' (E181's step-2 panel "
                 "path on validation2 at 3 s); every row of parts B and P waits on all four"),
         why="part P reads the APL16 input at 2 s and the held-out panels at 3 s; E181's part I checked the APL16 path"),
    dict(id='identity_gate', point="'checked with 0 differing counts'",
         chosen=IDENTITY_GATE, why="E181's rulings on its part I (edit 2), whose runner this is"),
    dict(id='bar_held_only', point="'the SD of megamat's stage error over them ... as 0.063 was read'",
         chosen=("over the held reads of part B's 36, the unheld named; read once all 36 are done (or the stop rule "
                 "stops part B)"),
         why="E147's population was read over its held model flies (all 36 on T held)"),
    dict(id='stop_timing', point="'part B stops there'",
         chosen=("as soon as a seventh failed hold among the first 18 is recorded, no further part-B read is ready; "
                 "part P is not stopped"),
         why="the stop rule names part B only"),
    dict(id='abc_bounds', point="'0.070 or less', 'between 0.070 and 0.094', 'over 0.094'",
         chosen=("(a) bar <= 0.070, (b) 0.070 < bar <= 0.094, (c) bar > 0.094; beside, each fall on record named beyond "
                 "the bar or not at its exact value (change < -bar), a disagreement with the letter's words a near-tie"),
         why="the thresholds are the falls rounded; the exact falls are -0.0666, -0.0936 and -0.0702"),
    dict(id='p_class', point="'E181's classes, with the family and the fitted model as references'",
         chosen=("E181's arm_record of the arm with its megamat and APL16 reads on T E181's (step 1) and on S and the "
                 "panels this experiment's; (d) its class with the bar of record is 'holds', (e) 'megamat only'; the "
                 "classes at 0.063 and at the bar at 3 s beside"),
         why="the entry: E181's classes keep their bar of 0.030"),
    dict(id='f_reads', point="'(f) A realism flag on an APL16 read'",
         chosen="part P's four APL16 reads (on S); E181's four on T beside, from the same rows",
         why="E181's T reads were read and flagged in E181's score"),
    dict(id='code_state', point="the code a read rests on",
         chosen=("E175's code_state over CODE_FILES (this script, E147's two modules and lock, E177's, E178's, E181's "
                 "lock and E181's CODE_FILES) with olfsysm's build; step I is made for each state, a lane refuses "
                 "without it, and each read's row carries its digest"),
         why="E181's and E175's lanes"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E198's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E198\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E198')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def lock_contents(step0: Optional[Mapping] = None) -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the parts, the
    identities, the planned reads and the budget, the bars, the record (step 0), the coordinates of part P's bases
    (E181's lock's), the classes, the outcomes, realism, OPEN_POINTS, CODE_FILES and the other experiments' locks'
    sha256."""
    from experiments import E147_megamat_input_flies as A147
    from experiments import E147_reads as R147
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    s0 = step0_record() if step0 is None else step0
    lock181 = E181.require_lock(check=False)
    planned = planned_rows()
    bases = sorted({E181.parse_spec(d['arm']).base for d in IDENTITIES.values() if d['kind'] == 'arm'}
                   | {ACCOM_SPEC.base})
    windows, record = P.windows_for(PANEL, B_PULSE)
    rec = s0['record']
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        part_b=dict(setting=B_SETTING, flies=list(FLIES), fly_keys={f: A147.fly_key(f) for f in FLIES},
                    input_variant=A147.DEVIATION, wirings=list(B_WIRINGS), pulse=B_PULSE,
                    timing=P.timing_kws(B_PULSE), windows={k: list(v) for k, v in windows.items()}, record=record,
                    start=R147.STARTS[B_SETTING], hold_tol=HOLD_TOL, first=B_FIRST, max_failed=B_MAX_FAILED,
                    first_tags=b_first_tags(), reading=B_READING),
        part_p=dict(arm=ACCOM_ARM, spec=ACCOM_SPEC.record(), kws=ACCOM_SPEC.kwargs(),
                    z={b: E181.lock_z(lock181, b) for b in bases},
                    step2=[P.read_tag(pt) for _, pt in E181.planned_reads('step2', [ACCOM_ARM])],
                    pulses=dict(P.PULSES), e181_lock_sha256=lock181.get('sha256'),
                    e181_bound_level=lock181['classes'].get('bound_level')),
        identities=dict(checks={k: dict(v) for k, v in IDENTITIES.items()}, gate=IDENTITY_GATE,
                        hold_rtol=E181.HOLD_PARAM_RTOL, window_tol=P.WINDOW_TOL),
        waves=WAVES, budget=BUDGET,
        reads=dict(planned=[{k: r[k] for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in WAVES},
                   order="step I, part B (per wiring P3, P4, M2, M3, the input flies f0 to f8), part P (E181's step-2 "
                         "order)", tag='<arm>_<panel>_<wiring>; step I identity-<check>',
                   claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json'),
        bars=dict(of_record_3s=BAR_OF_RECORD_3S, half_second=BAR_HALF_SECOND, thresholds=list(THRESHOLDS),
                  spreads_e181=rec['spreads'], g_spreads_e181=rec['g_spreads'],
                  half_second_ruling="Tom, 2026-12-20 10:40: megamat's bar is 0.063, the model flies' spread (E147)",
                  of_record_words="E181's classes keep their bar of 0.030 (the wirings' spread of megamat's stage "
                                  "error at the flies' pulses); the classes at 0.063 and at the bar at 3 s go beside"),
        record=dict(values=rec['values'], changes=rec['changes'], se=rec['se'], words=RECORD_WORDS,
                    names=RECORD_NAMES, falls=list(FALLS), flies=s0.get('flies'), cmix=rec['cmix'],
                    accom_class_of_record=rec['accom_class'], accom_adds=rec['accom_adds']),
        quoted=dict(values=QUOTED, tol=QUOTED_TOL), step0=s0,
        outcomes=OUTCOMES, closes=list(CLOSES), realism=list(REALISM), open_points=list(OPEN_POINTS),
        code_files=list(CODE_FILES),
        locks=dict(e181=_sha256_file(E181.LOCK_COPY), e181_rulings=_sha256_file(E181.RULINGS_COPY),
                   e175=_sha256_file(P.LOCK_COPY), e175_rulings=_sha256_file(P.RULINGS_COPY),
                   e147=_sha256_file(A147.LOCK_COPY)),
        concentrations=H.APPROX_CONC_NOTE, holds=("Pratyush's hemibrain only; no olfsysm change; no input factor; no "
                                                  "fit, no search; only Yang's processed products; Remy's bouton fly "
                                                  "2022-10-21 fly02 out (E134's lock); the mixtures held out"),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256', 'step0')


def write_lock(log=print) -> dict:
    """Step 0 and the lock (`lock_contents`) written to experiments/E198_lock.json and results/.../lock.json with the
    same bytes, step0.json beside; commit the first before any read. Once reads exist, a new lock may change only
    VOLATILE entries and the commits."""
    s0 = step0_record(log)
    _write_json(out_dir() / 'step0.json', dict(s0, time=_now(), host=_host(), **_commits()))
    rec = lock_contents(s0)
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


def check_lock(lock: Mapping) -> None:
    """ValueError unless the code's planned reads, budget, waves, bars, thresholds and stop rule are the lock's."""
    bad = []
    if [{k: r[k] for k in LIST_KEYS} for r in planned_rows()] != list((lock.get('reads') or {}).get('planned') or []):
        bad.append('the planned reads')
    if lock.get('budget') != BUDGET or {w: d.get('budget') for w, d in (lock.get('waves') or {}).items()} != \
            {w: d['budget'] for w, d in WAVES.items()}:
        bad.append('the budget')
    b = lock.get('bars') or {}
    if b.get('of_record_3s') != BAR_OF_RECORD_3S or b.get('half_second') != BAR_HALF_SECOND or \
            list(b.get('thresholds') or []) != list(THRESHOLDS):
        bad.append('the bars')
    pb = lock.get('part_b') or {}
    if pb.get('first') != B_FIRST or pb.get('max_failed') != B_MAX_FAILED or pb.get('pulse') != B_PULSE or \
            list(pb.get('wirings') or []) != list(B_WIRINGS) or list(pb.get('flies') or []) != list(FLIES):
        bad.append('part B')
    pp = lock.get('part_p') or {}
    if pp.get('arm') != ACCOM_ARM or pp.get('kws') != ACCOM_SPEC.kwargs():
        bad.append('part P')
    if set((lock.get('identities') or {}).get('checks') or {}) != set(IDENTITIES):
        bad.append('step I')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E198_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's `amended_from`);
    the code's constants the lock's (`check_lock`). PermissionError otherwise. Its sha256 in 'sha256', the shared
    copy's in 'results_sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part step0, then commit it)')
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
    the lock before it (E195's `copy_lock`)."""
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

PARTS: Tuple[str, ...] = ('step0', 'copy-lock', 'identity', 'plan', 'list', 'read', 'score', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--which', nargs='*', default=list(IDENTITY_KEYS), choices=list(IDENTITY_KEYS),
                    help="--part identity: which checks (all four by default)")
    ap.add_argument('--lane', default=None, help="--part read: '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--waves', nargs='*', default=None, choices=list(LANE_WAVES), help='--part read: only these waves')
    ap.add_argument('--panels', nargs='*', default=None, help='--part read: only these panels')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'step0':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        st = rec.get('state')
        if st != 'exact':
            raise SystemExit(f"{LABEL} step I is {st}: {rec.get('states')}")
    elif a.part == 'plan':
        part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        print(f'{LABEL} variants.csv: {len(write_variants())} runs', flush=True)
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves, a.panels)


if __name__ == '__main__':
    main()

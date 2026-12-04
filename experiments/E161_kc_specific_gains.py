#!/usr/bin/env python3
"""E161, the KC-specific gains under the stage target: the breadth that weights APL taken over more odors and on both
directions of the KC-APL loop, and a KC's threshold scaled to its input, at fixed scales on the family, both response
rates held again (experiment_priorities.md, E161; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-12-03 11:37). No fit, no search, no gate adopted, no setting chosen.

"The family" is C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83's `members`,
`saved_fit`), S = real, P1, P2, M1 and T = P3, P4, M2, M3, as in E136 and E139. An arm changes one KC-specific gain of
the family and nothing else (`ARMS`, `ArmSpec`):
- K0: no breadth weighting of APL->KC (exponent 0); KP1, KP2: the family's breadth permuted among KCs of the same type
  and claw number (two draws); both controls;
- B1: the breadth over all the odors on hand at the family's exponent 2; B2: the same without the read panel's odors;
- T1, T2: the KC->APL weights times the family's breadth factor at exponents 1 and 2, APL->KC kept; T3: B1 with T1;
- H1, H2: each KC's threshold times (W / mean W) ** 0.25 and 0.5, W its summed PN->claw weight (E71's form), the breadth
  taken again under it; D1, D2: times (drive / mean drive) ** 0.5 and 1, the drive over the odors on hand, the breadth
  taken again under it; DL: the better of D1 and D2 (`choose_dl`) with the drive leaving the read panel's odors out;
- F: the family itself through the arms' path (part I's identity; the family's reads are its saved runs).

Definitions (the lock, experiments/E161_lock.json, written by `--part lock` and committed before any arm is read):
- the odors on hand: the model inputs of megamat, validation2, the mixture sessions and the APL16 panel (E134's
  `panel_input`), side by side, a stimulus that two inputs share with the same values (the APL16 input's 16 are
  megamat's 12 and validation2's 4) once; a stimulus whose odor string recurs with other values (megamat's and the
  control session's ms and va at -3) kept under a renamed odor string ('<abbrev>-<session> @ <conc>'): 55 stimuli.
  These are ORN recordings; no KC recording enters a weight or a threshold;
- a panel's odors (for the leave-out arms B2 and DL): the abbreviations of its input's stimuli; a stimulus of the odors
  on hand is left out when its abbreviation is among them, at any concentration, and a mixture of a session (kmix,
  cmix, at any dilution) when a single odor of its session is among them (rulings, point 4): megamat's read leaves 28
  of the 55 out, validation2's 22, the mixtures' 21, the APL16 panel's 26;
- a breadth: each KC's summed APL-off spike count over a set of stimuli in the family's tuned base (E10's bouton base at
  E3's parameters, on the wiring), as the family's own (E83's `wiring_parts`) is taken over the APL16 input; the odors on
  hand are run in one APL-off pass (per-stimulus independence checked in part I: the pass's APL16 columns give the
  family's breadth exactly, and each panel's columns its own pass's counts);
- a breadth factor: ((breadth + 1) / mean(breadth + 1)) ** k over the model's KCs (pyolfsysm.rebuild.breadth_weights),
  applied to the per-claw APL->KC (or KC->APL) weights of the KC; exponent 0 leaves the weights as they are;
- a KC's drive: the mean over the stimuli of its summed claw input in the model's response window (kcq.stage_readings
  MODEL_WINDOW), APL off (the claws' input does not depend on the KCs' parameters with APL off), spontaneous input
  included; the window minus the settled pre-odor window ('drive_evoked') is saved beside;
- a threshold factor: (x / mean x) ** p over the model's KCs, x the summed PN->claw weight (E10's
  `kc_input_thr_factor`) or the drive; the simulator's `kc_thr_factor`, the same in the APL-on and APL-off runs; power
  0 gives exactly 1 for every KC; "the breadth taken again under it": E71's pre-pass (E10's `input_scaled_prepass`, here
  for any factor, `prepass_breadth`): the base with APL off and the factor, its common threshold re-tuned to the
  factor-free run's APL-off response count, the breadth over the APL16 input;
- the hold (HOLD_FORM, E139's, of record as ruled; notes/E161_rulings.md, point 1): both response rates held again
  as E139's reads held them (E136's `hold_at`, E77's `hold_rates`, E69's bisections): the somatic threshold bisected
  with APL off on the APL-off count, then one factor on the APL->KC scale with KC->APL and bouton->APL tied on the
  APL-on count (brackets 0.1 to 10 from the read's start); APL->bouton and KC-KC stay the family's. "Cannot hold a
  response rate" is E139's rule: a bracket's bound, or a rate more than E136's HOLD_TOL from its target. The entry's
  E71 form (one factor on APL->KC and APL->bouton) is superseded and not read (HOLD_FORMS['E71'] is kept for the
  record);
- a read's start and targets: the family's own saved run on that panel and wiring (megamat E134's megamat_held,
  validation2 E136's family read, the mixtures E134's mixtures_held, APL16 the wiring's fit, E90's part B) and that
  run's own response counts with APL on and off (E136's `read_targets` recorded beside: E134's held runs lie up to a
  response or so from them), so that the family through the arms' path returns them unchanged and an arm differs from
  the family only by its gain, at the family's counts;
- a read: one arm on one wiring and one panel (`read`), claimed by file under results/.../claims/<tag>/; "a read" of
  the entry (one arm on one wiring, all four panels) is four of them.

Parts (CLI `--part`):
- lock: writes experiments/E161_lock.json (commit it before any arm is read; `require_lock` checks it is committed and
  unchanged);
- identity (part I, on the hemibrain with all four panels at the pushed commit, and on each wiring before its arms are
  read: the T wirings before the T lanes, the S wirings before part S): the odors on hand in one pass against each
  panel's own pass and against the family's breadth, then F through the arms' path on each panel's input against the
  family's saved run (0 differing counts and responses, both holds at factor 1); results/.../identity_<wiring>.json; a
  wiring that fails stops its arms (outcome (z));
- read (parts B, T, H and S): `--arms ... --wirings T|S|all [--reverse]`, every (arm, wiring, panel) not done or
  claimed elsewhere; DL is skipped until `choose_dl` has written dl_choice.json (`--part dl`);
- dl: the better of D1 and D2 on T (the lower mean megamat stage error on strength against all flies), for DL;
- score: the classes as scored in E139 on the wirings each arm is read on, the co-response (E160's lock), the bands and
  the APL-effect statistics (`part_score`);
- variants (no simulation): variants.csv, one row per read the model-output archive holds with its parameters, for
  the archive's params.csv (`write_variants`; archive_tools/archive_model_outputs.py takes it, the runs written in
  place).

Outputs: results/E161_kc_specific_gains/ (reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/,
identity_<wiring>.json, dl_choice.json, onhand/<wiring>_*.parquet: the odors on hand's APL-off counts and the drives,
prepass/: the breadths under each threshold factor, score_*.csv, classes.json); runs in outputs/E161_kc_specific_gains/
read/ and data/model_outputs/E161_kc_specific_gains/read/ (E134's step-3 layout), each with <tag>_factors.parquet (every
KC's type, claws, breadth, APL->KC, KC->APL and threshold factors, drive and threshold).

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change (the per-KC weights enter as
make_fixed_param_kc_simulator's unscaled weights, set in place as E83's WiringModel sets a profile; the thresholds by its
`kc_thr_factor`); no input factor changed or searched; nothing published.

Usage (from the repository root):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E161_kc_specific_gains --part read --lane <host> --arms K0 KP1 KP2 B1 B2 --wirings T [--reverse]
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import socket
import subprocess
import time
from dataclasses import asdict, dataclass
from functools import partial
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E161_kc_specific_gains'
SCRIPT = 'experiments/E161_kc_specific_gains.py'
LOCK_PATH = H.HERE / 'experiments' / 'E161_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
# the panels a read covers (E136's READ_PANELS); their inputs are the odors on hand
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the family's breadth exponent (E83's BREADTH_K)
FAMILY_EXP = 2.0
# the permuted control's draws: arm -> draw (the generator's seed is [KP_SEED, draw, the wiring's seed index])
KP_SEED = 161
KP_DRAWS: Dict[str, int] = {'KP1': 1, 'KP2': 2}
# the hold forms: E139's (E136's `hold_at`, E77's `hold_rates`: E77's TIED_ON, THR_BRACKET, THR_STEP, APL_BRACKET and
# APL_STEP, E69's BISECT_ITERS; the tests check they are E77's), of record as ruled, and the entry's E71 form, superseded
# before any arm was read and kept for the record
HOLD_FORMS: Dict[str, dict] = {
    'E71': dict(tied_on=('wAPLKC_scale', 'wAPLPN_scale'), thr_bracket=(0.1, 10.0), thr_step=1.1,
                apl_bracket=(1 / 32, 32.0), apl_step=1.4),
    'E139': dict(tied_on=('wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale'), thr_bracket=(0.1, 10.0), thr_step=1.1,
                 apl_bracket=(0.1, 10.0), apl_step=1.25),
}
HOLD_FORM = 'E139'
# the rulings of 2026-12-03 on the code's eleven points, before any arm was read
RULINGS = dict(note='notes/E161_rulings.md',
               planner='planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 12:40')
# mixtures (any dilution) are named by these prefixes; a mixture is left out with a single odor of its session
MIXTURE_PREFIXES: Tuple[str, ...] = ('kmix', 'cmix')
# the APL-off condition (APL->KC and APL->bouton at 0; the family has no APL-off parameters of its own)
APL_OFF: Dict[str, float] = {'wAPLKC_scale': 0.0, 'wAPLPN_scale': 0.0}
# the drive's window (kcq.stage_readings' windows: 'win' MODEL_WINDOW, 'pre_settled' SETTLED_PRE_WINDOW)
DRIVE_WINDOW, DRIVE_PRE = 'win', 'pre_settled'
# DL's choice: the D arms it chooses from
DL_FROM: Tuple[str, ...] = ('D1', 'D2')
# the families of parts (the lanes' arms)
PART_ARMS: Dict[str, Tuple[str, ...]] = {
    'B': ('K0', 'KP1', 'KP2', 'B1', 'B2'),
    'T': ('T1', 'T2', 'T3'),
    'H': ('H1', 'H2', 'D1', 'D2', 'DL'),
}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name.
        part: the part that reads it ('I' for F).
        breadth: the breadth behind its APL->KC weights: 'family' (the lab input's, E83's `wiring_parts`), 'perm' (the
            family's permuted, `permuted_breadth`), 'on_hand' (all the odors on hand), 'leave_out' (the odors on hand
            without the read panel's), 'under_thr' (the family's taken again under the arm's threshold factor,
            `prepass_breadth`).
        apl_exp: the APL->KC breadth exponent (0: unweighted).
        kcapl_exp: the KC->APL exponent on the family's breadth (0: the KC->APL weights as the family's).
        thr_form: None, 'claws' (the summed PN->claw weight, E71's form) or 'drive' (the KC's drive).
        thr_power: the threshold factor's power ('dl' for DL: D1's or D2's, from dl_choice.json).
        drive_leave_out: the drive without the read panel's odors (DL).
        description: in plain words.
    """
    name: str
    part: str
    breadth: str
    apl_exp: float
    kcapl_exp: float = 0.0
    thr_form: Optional[str] = None
    thr_power: object = 0.0
    drive_leave_out: bool = False
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('F', 'I', 'family', FAMILY_EXP, description="the family through the arms' path"),
    ArmSpec('K0', 'B', 'family', 0.0, description='no breadth weighting of APL->KC (exponent 0)'),
    ArmSpec('KP1', 'B', 'perm', FAMILY_EXP,
            description="the family's breadth permuted among KCs of the same type and claw number, draw 1"),
    ArmSpec('KP2', 'B', 'perm', FAMILY_EXP,
            description="the family's breadth permuted among KCs of the same type and claw number, draw 2"),
    ArmSpec('B1', 'B', 'on_hand', FAMILY_EXP, description='the breadth over all the odors on hand, exponent 2'),
    ArmSpec('B2', 'B', 'leave_out', FAMILY_EXP,
            description="the breadth over the odors on hand without the read panel's odors, exponent 2"),
    ArmSpec('T1', 'T', 'family', FAMILY_EXP, kcapl_exp=1.0,
            description="KC->APL times the family's breadth factor at exponent 1, APL->KC kept"),
    ArmSpec('T2', 'T', 'family', FAMILY_EXP, kcapl_exp=2.0,
            description="KC->APL times the family's breadth factor at exponent 2, APL->KC kept"),
    ArmSpec('T3', 'T', 'on_hand', FAMILY_EXP, kcapl_exp=1.0, description='B1 with T1'),
    ArmSpec('H1', 'H', 'under_thr', FAMILY_EXP, thr_form='claws', thr_power=0.25,
            description="each KC's threshold times (W / mean W) ** 0.25, the breadth taken again under it"),
    ArmSpec('H2', 'H', 'under_thr', FAMILY_EXP, thr_form='claws', thr_power=0.5,
            description="each KC's threshold times (W / mean W) ** 0.5, the breadth taken again under it"),
    ArmSpec('D1', 'H', 'under_thr', FAMILY_EXP, thr_form='drive', thr_power=0.5,
            description="each KC's threshold times (drive / mean drive) ** 0.5 over the odors on hand"),
    ArmSpec('D2', 'H', 'under_thr', FAMILY_EXP, thr_form='drive', thr_power=1.0,
            description="each KC's threshold times (drive / mean drive) ** 1 over the odors on hand"),
    ArmSpec('DL', 'H', 'under_thr', FAMILY_EXP, thr_form='drive', thr_power='dl', drive_leave_out=True,
            description="the better of D1 and D2 with the drive leaving the read panel's odors out"),
)}


# ---------------------------------------------------------------------------
# folders and records

def out_dir() -> Path:
    """<shared>/results/E161_kc_specific_gains/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E161_kc_specific_gains/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E161_kc_specific_gains/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    return x.item() if hasattr(x, 'item') else str(x)


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=_json_default) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _put_parquet(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp)
    os.replace(tmp, path)


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _sha(x) -> str:
    a = np.ascontiguousarray(np.asarray(x, dtype=float), dtype='<f8')
    return hashlib.sha256(a.tobytes()).hexdigest()


def _family_module():
    """E136's module with its measure set to E139's (strength by odor alone; restored by the caller's context)."""
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


# ---------------------------------------------------------------------------
# pure pieces (no simulation; the tests plant values)

def breadth_factor(breadth: pd.Series, k: float) -> pd.Series:
    """((breadth + 1) / mean(breadth + 1)) ** k per KC, the mean over the KCs of `breadth` (pyolfsysm.rebuild's
    `breadth_weights` factor); exactly 1 for every KC at k = 0."""
    bp1 = breadth.astype(float) + 1.0
    return (bp1 / bp1.mean()) ** float(k)


def weighted(w0: pd.Series, breadth: pd.Series, k: float) -> pd.Series:
    """Per-claw weights `w0` (index with a 'kc_id' level) times their KC's breadth factor at exponent `k`
    (pyolfsysm.rebuild's `breadth_weights`, which the family's APL->KC weights are; `w0` itself, values unchanged, at
    k = 0)."""
    from pyolfsysm.rebuild import breadth_weights
    return breadth_weights(w0, breadth, float(k))


def power_factor(x: pd.Series, power: float) -> pd.Series:
    """(x / mean x) ** power per KC, the mean over the KCs of `x`; exactly 1 for every KC at power 0. ValueError where
    an x is not positive."""
    v = x.astype(float)
    if not (v > 0).all():
        raise ValueError(f'{int((v <= 0).sum())} KCs with x <= 0: the factor is undefined')
    if float(power) == 0.0:
        return pd.Series(1.0, index=x.index)
    return (v / v.mean()) ** float(power)


def permuted_breadth(breadth: pd.Series, kc_type: pd.Series, n_claws: pd.Series, seed) -> pd.Series:
    """The breadth permuted among KCs of the same type and claw number (the control KP): within each group of KCs with
    one type and one number of claws, the group's breadth values are shuffled (numpy's default_rng(seed)), so the
    distribution of the breadth, and of the weights it gives, is kept in every group and overall.

    Args:
        breadth, kc_type, n_claws: per KC, indexed by KC id (the same KCs).
        seed: numpy's seed (an int or a sequence of ints).
    """
    if not (breadth.index.equals(kc_type.index) and breadth.index.equals(n_claws.index)):
        kc_type, n_claws = kc_type.reindex(breadth.index), n_claws.reindex(breadth.index)
        if kc_type.isna().any() or n_claws.isna().any():
            raise ValueError('kc_type and n_claws must cover the KCs of breadth')
    rng = np.random.default_rng(seed)
    out = breadth.astype(float).copy()
    keys = pd.DataFrame({'t': kc_type.astype(str).to_numpy(), 'n': n_claws.astype(int).to_numpy()})
    for _, idx in sorted(keys.groupby(['t', 'n']).indices.items()):
        vals = out.iloc[idx].to_numpy()
        out.iloc[idx] = vals[rng.permutation(len(idx))]
    return out


def is_mixture(abbrev: str) -> bool:
    """Whether a stimulus is a mixture of its session (kmix, cmix at any dilution: MIXTURE_PREFIXES)."""
    return str(abbrev).startswith(MIXTURE_PREFIXES)


def kept_stimuli(stimuli: pd.DataFrame, exclude_abbrevs: Sequence[str] = ()) -> List[str]:
    """The stimuli of the odors on hand (`stimuli`: one row per stimulus, columns 'key', 'abbrev' and, for the mixture
    rule, 'session', as `on_hand` gives) not left out for `exclude_abbrevs` (a read panel's odors), as keys in order: a
    stimulus is left out when its abbreviation is among them (any concentration), and a mixture (`is_mixture`) when a
    single odor of its session is among them (rulings, point 4)."""
    ex = set(map(str, exclude_abbrevs))
    ab = [str(a) for a in stimuli['abbrev']]
    ses = [str(x) for x in stimuli['session']] if 'session' in stimuli.columns else [None] * len(ab)
    hit = {x for x, a in zip(ses, ab) if x is not None and not is_mixture(a) and a in ex}
    return [str(k) for k, a, x in zip(stimuli['key'], ab, ses) if a not in ex and not (is_mixture(a) and x in hit)]


def arm_weights(spec: ArmSpec, wAPLKC0: pd.Series, wKCAPL0: pd.Series, breadths: Mapping[str, pd.Series]
                ) -> Tuple[pd.Series, pd.Series]:
    """An arm's unscaled APL->KC and KC->APL weights (per claw) from the base's normalized ones: APL->KC times the
    breadth factor of `breadths[spec.breadth]` at `spec.apl_exp`; KC->APL times the family's breadth factor
    (`breadths['family']`) at `spec.kcapl_exp`, or `wKCAPL0` itself at 0. At `apl_exp` 0 the breadth plays no part and the
    APL->KC weights are `wAPLKC0`'s values (K0)."""
    wa = weighted(wAPLKC0, breadths['family' if spec.apl_exp == 0 else spec.breadth], spec.apl_exp)
    wk = wKCAPL0 if not spec.kcapl_exp else weighted(wKCAPL0, breadths['family'], spec.kcapl_exp)
    return wa, wk


# ---------------------------------------------------------------------------
# the lock

def stimuli_table() -> pd.DataFrame:
    """The odors on hand as a table, one row per stimulus in `on_hand`'s order: key ('<session>|<odor string>' of the
    input it is first found in), session, odor (the input's odor string), model_odor (the string the combined input
    carries: renamed '<abbrev>-<session> @ <conc>' where the string recurs with other values), abbrev, inputs (the
    panels' inputs that hold it, '+'-joined)."""
    return on_hand()[1]


def _e139_spreads() -> Dict[str, float]:
    """E139's spreads of the family as scored (results/E139_normalization_ladder/classes.json 'spreads': megamat's on
    the measure against E136's held-out half, and the held-out panels'), the bar the score checks its own against."""
    rec = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    return {k: float(v) for k, v in (rec.get('spreads') or {}).items()}


def lock_contents() -> dict:
    """The definitions the lock fixes (`write_lock`), with the odors on hand and each panel's left-out stimuli."""
    from experiments import E134_population_baseline as B
    st = stimuli_table()
    panel_odors = {p: sorted(set(H.abbrev_columns(B.panel_input(p)).columns)) for p in PANELS}
    left = {p: [k for k in st.key if k not in set(kept_stimuli(st, panel_odors[p]))] for p in PANELS}
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, script=SCRIPT,
        family="C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83)",
        wirings=dict(S=['real', 'P1', 'P2', 'M1'], T=['P3', 'P4', 'M2', 'M3']),
        arms={k: asdict(v) for k, v in ARMS.items()},
        part_arms={k: list(v) for k, v in PART_ARMS.items()},
        panels=list(PANELS),
        odors_on_hand=json.loads(st.to_json(orient='records')),
        n_stimuli=int(len(st)),
        panel_odors=panel_odors, left_out=left,
        leave_out_rule=("a stimulus is left out when its abbreviation is among the read panel's, at any concentration, "
                        "and a mixture (kmix, cmix, at any dilution) when a single odor of its session is among them"),
        breadth=("each KC's summed APL-off spike count over the stimuli, in E10's bouton base at E3's parameters on the "
                 "wiring (the family's breadth over the APL16 input)"),
        breadth_factor='((breadth + 1) / mean(breadth + 1)) ** k over the KCs (pyolfsysm.rebuild.breadth_weights)',
        family_exp=FAMILY_EXP,
        kp=dict(seed=KP_SEED, draws=KP_DRAWS, groups='KC type and number of claws in the wiring'),
        drive=dict(window=DRIVE_WINDOW, pre=DRIVE_PRE,
                   definition=("the mean over the stimuli of the KC's summed claw input in the response window, APL "
                               "off, spontaneous input included ('drive'); window minus settled pre-odor beside "
                               "('drive_evoked')")),
        threshold_factor='(x / mean x) ** p over the KCs; kc_thr_factor in the APL-on and APL-off runs alike',
        prepass=("E71's: the base with APL off and the factor, fixed_thr re-tuned by E69's bisect_factor (E10's "
                 "PREPASS brackets) to the factor-free run's APL-off count, the breadth over the APL16 input"),
        hold=dict(form=HOLD_FORM, **HOLD_FORMS[HOLD_FORM], off=APL_OFF,
                  note=("E139's, of record as ruled (rulings, point 1): E136's hold_at, E77's hold_rates: the somatic "
                        "threshold bisected with APL off, then one factor on APL->KC with KC->APL and bouton->APL tied; "
                        "APL->bouton and KC-KC the family's; 'cannot hold a response rate' is E139's rule (a bracket's "
                        "bound, or a rate more than E136's HOLD_TOL from its target); the entry's E71 form is "
                        "superseded and not read"),
                  hold_tol=0.005),
        start=("the family's saved run on the panel and wiring (megamat E134 megamat_held, validation2 E136's family "
               "read, mixtures E134 mixtures_held, APL16 the wiring's fit), held at that run's own response counts "
               "with APL on and off (E136's read_targets recorded beside)"),
        dl=dict(choose_from=list(DL_FROM), rule=("the lower mean over T of the megamat stage error on strength by odor "
                                                  "against all flies (E136's score_megamat, half None), among the D arms "
                                                  "whose megamat reads are held on every T wiring; an exact tie to D1; "
                                                  "neither held, DL is not read")),
        spread=dict(
            bar=("megamat's spreads, on the measure and in the guard: the SD over the family's eight wirings of its "
                 "values against E136's held-out half, as E136 scored them (checked against E139's classes.json within "
                 "1e-9); the held-out panels' are the same under both"),
            beside=("the spreads against all flies, with the classes under them; a class that differs between the "
                    "two is a near-tie (rule 5)"),
            e139_values=_e139_spreads()),
        classes=("megamat read against all its flies; an arm read on S classed on all eight wirings, an arm read on T "
                 "only compared and not classed; outcome (z): an arm whose holds fail on two or more of the four T "
                 "wirings stops and is not read on S, with one failed hold it keeps no class"),
        coresponse=dict(source="E160's run_coresponse(run, reading, wiring) after E160's lock",
                        readings=list(CO_READINGS),
                        falls_and_moves="read on the error's absolute value",
                        part_s="part S's list is final only once the co-response is read; none is closed before"),
        pattern_of_sharing=("E154's pattern term (split_terms on the read's own sharing views, E154's reread_split), for "
                            "K0 and the family, at megamat's somata and validation2's baseline somata (validation2/k), "
                            "against all flies; its spread the SD over the family's eight wirings, megamat's against "
                            "E136's held-out half; until read, 'the weighting does nothing off its panel' is 'not read'"),
        kp_share="the score records, per wiring and draw, the share of KCs whose breadth a draw changed",
        rulings=dict(RULINGS, points=11, superseded_lock='36dfa63e19c1 (2026-12-03 12:20)'),
        measure="strength by odor (E139's, E136's MEASURES['strength']); every view beside",
        time=_now(), host=_host())


def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(body, sort_keys=True, default=_json_default).encode()).hexdigest()


def write_lock() -> dict:
    """The definitions, written to experiments/E161_lock.json (with their sha256) before any arm is read; commit it."""
    rec = lock_contents()
    rec['sha256'] = _lock_sha(rec)
    LOCK_PATH.write_text(json.dumps(rec, indent=1, default=_json_default) + '\n')
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: RuntimeError if absent, its sha256 does not match its contents, or (with `check_git`) it is
    not committed or has uncommitted changes."""
    if not LOCK_PATH.exists():
        raise RuntimeError(f'{LOCK_PATH} is not written (--part lock, then commit it)')
    rec = json.loads(LOCK_PATH.read_text())
    if rec.get('sha256') != _lock_sha(rec):
        raise RuntimeError(f'{LOCK_PATH}: its sha256 does not match its contents')
    if check_git:
        rel = LOCK_PATH.relative_to(H.HERE)
        tracked = subprocess.run(['git', '-C', str(H.HERE), 'ls-files', '--error-unmatch', str(rel)],
                                 capture_output=True).returncode == 0
        clean = subprocess.run(['git', '-C', str(H.HERE), 'diff', '--quiet', 'HEAD', '--', str(rel)],
                               capture_output=True).returncode == 0
        if not (tracked and clean):
            raise RuntimeError(f'{rel} is not committed as it stands')
    return rec


# ---------------------------------------------------------------------------
# the odors on hand, the breadths, the drives

_ON_HAND: dict = {}


def on_hand() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The odors on hand: (the combined input, glomeruli x stimuli with columns ('panel', 'odor') as the inputs carry
    them, odor strings unique; `stimuli_table`'s table). Cached."""
    if 'x' not in _ON_HAND:
        from experiments import E134_population_baseline as B
        cols, vals, rows, idx = [], [], [], None
        seen: Dict[tuple, int] = {}
        strings: Dict[str, np.ndarray] = {}
        for p in PANELS:
            x = B.panel_input(p)
            if idx is None:
                idx = x.index
            elif not x.index.equals(idx):
                raise RuntimeError(f'{p}: the input has other glomeruli than {PANELS[0]}')
            for c in x.columns:
                v = x[c].to_numpy(dtype=float)
                if c in seen:
                    i = seen[c]
                    if not np.array_equal(vals[i], v):
                        raise RuntimeError(f'{c}: two inputs give it other values')
                    rows[i]['inputs'] += f'+{p}'
                    continue
                session, odor = str(c[0]), str(c[1])
                name, _, conc = odor.partition(' @ ')
                model_odor = odor
                if odor in strings and not np.array_equal(strings[odor], v):
                    model_odor = f'{name}-{session} @ {conc}'
                strings.setdefault(model_odor, v)
                seen[c] = len(vals)
                vals.append(v)
                cols.append((session, model_odor))
                rows.append(dict(key=f'{session}|{odor}', session=session, odor=odor, model_odor=model_odor,
                                 abbrev=H.odor_abbrev(odor), inputs=p))
        X = pd.DataFrame(np.column_stack(vals), index=idx,
                         columns=pd.MultiIndex.from_tuples(cols, names=['panel', 'odor']))
        if X.columns.get_level_values('odor').duplicated().any():
            raise RuntimeError('the odors on hand repeat an odor string')
        _ON_HAND['x'], _ON_HAND['st'] = X, pd.DataFrame(rows)
    return _ON_HAND['x'], _ON_HAND['st']


def _base(wiring: str):
    """E10's bouton base at E3's parameters on a wiring: (initial parameters, model kwargs with the wiring's claw x
    bouton matrix, the matrix)."""
    from experiments import E10_joint_fit as J
    from experiments import E83_cross_wiring_fit as E83
    from experiments.E12_breadth_apl import e3_bouton_params
    W = E83.wiring_parts(wiring)['W']
    init = {k: float(v) for k, v in e3_bouton_params().items() if k in J.PARAM_KEYS}
    return init, dict(J.base_kws(None), _wPNKC=W), W


def _stim_columns(counts: pd.DataFrame) -> List[str]:
    """The stimulus keys of a run on the combined input, in its column order (by model odor string)."""
    st = on_hand()[1].set_index('model_odor')
    od = counts.columns.get_level_values('odor') if isinstance(counts.columns, pd.MultiIndex) else counts.columns
    return [str(st.loc[str(o), 'key']) for o in od]


def on_hand_counts(wiring: str) -> pd.DataFrame:
    """The base with APL off on the odors on hand, on one wiring: KCs x stimulus keys (spike counts), in one pass,
    cached in results/.../onhand/<wiring>_off_spike_counts.parquet. On the first run its APL16 stimuli must give the
    family's breadth exactly (E83's `wiring_parts`; RuntimeError otherwise)."""
    from experiments import E83_cross_wiring_fit as E83
    path = out_dir() / 'onhand' / f'{wiring}_off_spike_counts.parquet'
    if path.exists():
        return pd.read_parquet(path)
    from pyolfsysm.mb_model import make_fixed_param_kc_simulator
    X, st = on_hand()
    init, kws, _ = _base(wiring)
    sim, _ = make_fixed_param_kc_simulator(X, initial_params=init, **kws)
    r, s = sim(dict(init, **APL_OFF))
    del sim
    gc.collect()
    s = s.astype(float)
    s.columns = pd.Index(_stim_columns(s), name='stimulus')
    apl16 = [k for k, i in zip(st.key, st.inputs) if 'apl16' in i.split('+')]
    fam = E83.wiring_parts(wiring)['breadth']
    b = pd.Series(s[apl16].sum(axis=1).to_numpy(), index=s.index.get_level_values(H.KC_ID_LEVEL))
    if not (b.index.equals(fam.index) and np.array_equal(b.to_numpy(), fam.to_numpy(dtype=float))):
        raise RuntimeError(f"{wiring}: the odors on hand's APL16 columns do not give the family's breadth")
    _put_parquet(s, path)
    return s


def breadth_over(counts: pd.DataFrame, keep: Optional[Sequence[str]] = None) -> pd.Series:
    """A breadth: each KC's summed APL-off spike count over the stimuli `keep` (default all) of `counts`, indexed by
    KC id."""
    c = counts if keep is None else counts[list(keep)]
    return pd.Series(c.sum(axis=1).to_numpy(dtype=float), index=counts.index.get_level_values(H.KC_ID_LEVEL))


def panel_abbrevs(panel: str) -> List[str]:
    """A panel's odors: the abbreviations of its input's stimuli (the lock's panel_odors)."""
    from experiments import E134_population_baseline as B
    return sorted(set(H.abbrev_columns(B.panel_input(panel)).columns))


def drive_table(wiring: str) -> Dict[str, pd.DataFrame]:
    """Each KC's summed claw input on the odors on hand with APL off ({'win', 'evoked'}: KCs x stimulus keys; the
    response window and the window minus the settled pre-odor window), from the family built on the combined input at
    its fit (the claws' input does not depend on the KCs' parameters with APL off); cached in results/.../onhand/."""
    paths = {k: out_dir() / 'onhand' / f'{wiring}_drive_{k}.parquet' for k in ('win', 'evoked')}
    if all(p.exists() for p in paths.values()):
        return {k: pd.read_parquet(p) for k, p in paths.items()}
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    X, st = on_hand()
    p = dict(E83.saved_fit(wiring)['p'])
    built = B.build_family(wiring, 'apl16', p, orn=X)
    r, s = built.sim(dict(p, **APL_OFF))
    mp, rv, order = built.vars()
    keys = _stim_columns(s)
    stg = B.read_model_stages(mp, rv, built.W, order, keys, built.glomeruli, ('pn', 'claw'))
    kc = built.W.index.get_level_values(H.KC_ID_LEVEL)
    out = {}
    for k, frame in (('win', stg[f'claw_{DRIVE_WINDOW}']), ('evoked', stg[f'claw_{DRIVE_WINDOW}'] - stg[f'claw_{DRIVE_PRE}'])):
        t = frame.groupby(np.asarray(kc), sort=False).sum()
        t.index.name = H.KC_ID_LEVEL
        t = t.reindex(s.index.get_level_values(H.KC_ID_LEVEL))
        t.columns = pd.Index([str(c) for c in t.columns], name='stimulus')
        out[k] = t.astype(float)
        _put_parquet(out[k], paths[k])
    del built
    gc.collect()
    return out


def kc_drive(wiring: str, keep: Optional[Sequence[str]] = None, kind: str = 'win') -> pd.Series:
    """A KC's drive: its mean summed claw input with APL off over the stimuli `keep` (default all the odors on hand)."""
    t = drive_table(wiring)[kind]
    return (t if keep is None else t[list(keep)]).mean(axis=1)


def kc_meta(wiring: str) -> pd.DataFrame:
    """Per KC of the model (in its output order, indexed by KC id): kc_type and n_claws (rows of the wiring's claw x
    bouton matrix), W (its summed PN->claw weight, E10's `kc_input_weight`)."""
    from experiments import E10_joint_fit as J
    from experiments import E83_cross_wiring_fit as E83
    s = E83.saved_fit(wiring)['saved']['on'][1]
    ids = s.index.get_level_values(H.KC_ID_LEVEL)
    types = s.index.get_level_values(H.KC_TYPE_LEVEL) if H.KC_TYPE_LEVEL in s.index.names else ['?'] * len(ids)
    W = E83.wiring_parts(wiring)['W']
    nc = pd.Series(np.asarray(W.index.get_level_values(H.KC_ID_LEVEL))).value_counts()
    out = pd.DataFrame({'kc_type': np.asarray(types, dtype=str)}, index=pd.Index(ids, name=H.KC_ID_LEVEL))
    out['n_claws'] = nc.reindex(ids).fillna(0).astype(int).to_numpy()
    out['W'] = J.kc_input_weight(W).reindex(ids).to_numpy(dtype=float)
    return out


def prepass_breadth(wiring: str, factor: pd.Series, tag: str, root: Optional[Path] = None,
                    label: str = 'E161') -> Tuple[pd.Series, dict]:
    """The breadth taken again under a threshold factor (E71's pre-pass, E10's `input_scaled_prepass` for any factor):
    the base on the APL16 input with APL off and each KC's threshold times `factor` (indexed by KC id), its common
    threshold re-tuned by E69's `bisect_factor` (E10's PREPASS brackets) to the factor-free run's APL-off response count;
    the factor-free run must give the family's breadth exactly. Cached in <root>/prepass/<wiring>_<tag>_* (`root`
    default results/E161_kc_specific_gains/; E164's D1L caches in its own results folder). Returns (breadth, record)."""
    from experiments import E10_joint_fit as J
    from experiments import E83_cross_wiring_fit as E83
    from experiments.E69_kc_firing_ceiling import bisect_factor
    d = (Path(root) if root is not None else out_dir()) / 'prepass'
    sp, rp = d / f'{wiring}_{tag}_off_spike_counts.parquet', d / f'{wiring}_{tag}.json'
    fsha = _sha(factor.to_numpy())
    if sp.exists() and rp.exists():
        rec = json.loads(rp.read_text())
        if rec.get('factor_sha256') == fsha:
            return breadth_over(pd.read_parquet(sp)), rec
    from pyolfsysm.mb_model import make_fixed_param_kc_simulator
    t0 = time.time()
    init, kws, _ = _base(wiring)
    sim, _ = make_fixed_param_kc_simulator(H.apl16_orn_deltas(), initial_params=init, **kws)
    r0, s0 = sim(dict(init, **APL_OFF))
    fam = E83.wiring_parts(wiring)['breadth']
    b0 = breadth_over(s0.astype(float))
    if not (b0.index.equals(fam.index) and np.array_equal(b0.to_numpy(), fam.to_numpy(dtype=float))):
        raise RuntimeError(f"{wiring}: the base's APL-off run does not give the family's breadth")
    f = factor.reindex(s0.index.get_level_values(H.KC_ID_LEVEL)).to_numpy(dtype=float)
    if np.isnan(f).any():
        raise ValueError(f'{wiring}: the factor lacks KCs of the model')
    target = int((r0.to_numpy(dtype=float) > 0.5).sum())
    g, (r, s), hist, at_bound = bisect_factor(
        lambda x: sim(dict(init, **APL_OFF, fixed_thr=init['fixed_thr'] * x), kc_thr_factor=f), target, int(r0.size),
        J.PREPASS_THR_BRACKET, J.PREPASS_THR_STEP, f'{label} pre-pass {wiring} {tag}')
    del sim
    gc.collect()
    rec = dict(wiring=wiring, tag=tag, thr_factor=float(g), fixed_thr=init['fixed_thr'] * float(g),
               base_fixed_thr=init['fixed_thr'], target_n_responses=target,
               n_responses=int((r.to_numpy(dtype=float) > 0.5).sum()), at_bound=bool(at_bound), n_sims=len(hist) + 1,
               factor_min=float(f.min()), factor_max=float(f.max()), factor_sha256=fsha,
               seconds=round(time.time() - t0, 1), history=hist, host=_host(), time=_now())
    _put_parquet(s.astype(float), sp)
    _write_json(rp, rec)
    return breadth_over(s.astype(float)), rec


def dl_power() -> float:
    """DL's power: that of the D arm dl_choice.json names (`choose_dl`); RuntimeError until it is written."""
    rec = _read_json(out_dir() / 'dl_choice.json')
    if rec and rec.get('arm') is None and rec.get('why'):
        raise RuntimeError(f"DL is not read: {rec['why']}")
    if not rec.get('arm'):
        raise RuntimeError('DL waits on dl_choice.json (--part dl, once D1 and D2 are read on T)')
    return float(ARMS[rec['arm']].thr_power)


def arm_power(spec: ArmSpec) -> float:
    return dl_power() if spec.thr_power == 'dl' else float(spec.thr_power)


def arm_factors(arm: str, wiring: str, panel: str) -> dict:
    """An arm's per-KC factors on a wiring for a read panel: 'meta' (`kc_meta`), 'breadth' (behind its APL->KC
    weights), 'breadths' (every breadth it uses), 'thr_factor' (None or per KC, indexed by KC id), 'drive' (where it has
    one), 'keep' (the stimuli kept where the arm leaves the panel's odors out), 'prepass' (the pre-pass's record), and
    'table' (one row per KC: kc_type, n_claws, W, breadth, apl_factor, kcapl_factor, thr_factor, drive, drive_evoked)."""
    from experiments import E83_cross_wiring_fit as E83
    spec = ARMS[arm]
    meta = kc_meta(wiring)
    fam = E83.wiring_parts(wiring)['breadth'].astype(float)
    breadths = {'family': fam}
    keep, drive, drive_ev, thr, prep = None, None, None, None, None
    if spec.breadth in ('on_hand', 'leave_out') or spec.thr_form == 'drive':
        st = on_hand()[1]
        if spec.breadth == 'leave_out' or spec.drive_leave_out:
            keep = kept_stimuli(st, panel_abbrevs(panel))
    if spec.breadth == 'perm':
        breadths['perm'] = permuted_breadth(fam, meta.kc_type.reindex(fam.index), meta.n_claws.reindex(fam.index),
                                            [KP_SEED, KP_DRAWS[arm], _seed_index(wiring)])
    if spec.breadth == 'on_hand':
        breadths['on_hand'] = breadth_over(on_hand_counts(wiring))
    if spec.breadth == 'leave_out':
        breadths['leave_out'] = breadth_over(on_hand_counts(wiring), keep)
    if spec.thr_form is not None:
        power = arm_power(spec)
        if spec.thr_form == 'claws':
            x = meta['W']
        elif spec.thr_form == 'drive':
            x = kc_drive(wiring, keep if spec.drive_leave_out else None).reindex(meta.index)
            drive = x
            drive_ev = kc_drive(wiring, keep if spec.drive_leave_out else None, 'evoked').reindex(meta.index)
        else:
            raise ValueError(f'{spec.thr_form=}')
        thr = power_factor(x, power)
        if spec.breadth == 'under_thr':
            tag = f'{spec.thr_form}{power:g}' + (f'_without_{panel}' if spec.drive_leave_out else '')
            breadths['under_thr'], prep = prepass_breadth(wiring, thr, tag)
    b = breadths['family' if spec.apl_exp == 0 else spec.breadth]
    tab = meta.copy()
    tab['breadth'] = b.reindex(meta.index).to_numpy()
    tab['apl_factor'] = breadth_factor(b, spec.apl_exp).reindex(meta.index).to_numpy()
    tab['kcapl_factor'] = (breadth_factor(fam, spec.kcapl_exp).reindex(meta.index).to_numpy() if spec.kcapl_exp
                           else 1.0)
    tab['thr_factor'] = 1.0 if thr is None else thr.reindex(meta.index).to_numpy()
    tab['drive'] = np.nan if drive is None else drive.to_numpy()
    tab['drive_evoked'] = np.nan if drive_ev is None else drive_ev.to_numpy()
    return dict(meta=meta, breadth=b, breadths=breadths, thr_factor=thr, drive=drive, keep=keep, prepass=prep,
                table=tab)


def _seed_index(wiring: str) -> int:
    from experiments import E136_stage_population_fit as F
    return F.seed_index(wiring)


# ---------------------------------------------------------------------------
# the model of an arm, its hold and its read

def start_point(wiring: str, panel: str) -> Tuple[Dict[str, float], object]:
    """A read's start: the family's saved run on the panel and wiring (E136's `load_read` of the family: megamat E134's
    megamat_held, validation2 E136's family read, the mixtures E134's mixtures_held, APL16 E90's part B) and its APL-on
    parameters (the saved run's, or the wiring's fit's for APL16). Returns (params, run)."""
    from experiments import E83_cross_wiring_fit as E83
    with _family_module() as F:
        run = F.load_read(F.ReadPoint(F.FAMILY, panel, wiring, None))
    if run is None:
        raise FileNotFoundError(f"the family's {panel} run on {wiring} is not saved")
    if panel == 'apl16':
        p = dict(E83.saved_fit(wiring)['p'])
    else:
        p = {k: float(v) for k, v in run.info['params'].items()}
    return p, run


def build_arm(arm: str, wiring: str, panel: str, params: Mapping[str, float], fac: Optional[dict] = None):
    """An arm's model on a wiring and a panel's input at `params` (E134's `build_family`, E83's builder with the lab
    input's breadth), its unscaled APL->KC and KC->APL weights then set in place to the arm's (`arm_weights`, as E83's
    WiringModel sets a profile) and its simulator taking the arm's threshold factor (`kc_thr_factor`). Returns (Built,
    factors)."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    spec = ARMS[arm]
    fac = fac if fac is not None else arm_factors(arm, wiring, panel)
    Pp = E83.wiring_parts(wiring)
    built = B.build_family(wiring, panel, dict(params))
    wa, wk = arm_weights(spec, Pp['wnorm']['wAPLKC'], Pp['wnorm']['wKCAPL'], fac['breadths'])
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    for name, w in (('wAPLKC_unscaled', wa), ('wKCAPL_unscaled', wk)):
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
    thr = fac['thr_factor']
    if thr is not None:
        f = thr.reindex(fac['meta'].index).to_numpy(dtype=float)
        sim0 = built.sim
        built.sim = partial(sim0, kc_thr_factor=f)
    built.info.update(arm=arm, e161_weights_sha256=dict(wAPLKC=_sha(wa.to_numpy()), wKCAPL=_sha(wk.to_numpy())),
                      e161_thr_factor_sha256=None if thr is None else _sha(thr.to_numpy()))
    return built, fac


def hold_arm(built, params: Mapping[str, float], targets: Tuple[int, int], size: int, label: str = '') -> dict:
    """Both response counts of an arm's model held again from `params` (HOLD_FORM's two bisections, pyolfsysm.tuning's
    `hold_rates`: the somatic threshold with APL off, then one factor on HOLD_FORM's tied scales with APL on; `size`
    the KCs x odors, for the printed rates)."""
    from experiments.E69_kc_firing_ceiling import BISECT_ITERS
    from pyolfsysm import tuning
    hf = HOLD_FORMS[HOLD_FORM]
    t_off, t_on = int(targets[0]), int(targets[1])
    return tuning.hold_rates(built.sim, dict(params), target_off=t_off, target_on=t_on,
                             size=int(size), off_params=dict(APL_OFF), tied_on=hf['tied_on'],
                             thr_bracket=hf['thr_bracket'], thr_step=hf['thr_step'], apl_bracket=hf['apl_bracket'],
                             apl_step=hf['apl_step'], label=label, max_iters=BISECT_ITERS)


def read_tag(arm: str, panel: str, wiring: str) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'B1_megamat_P3'."""
    if arm not in ARMS or panel not in PANELS:
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def _differ(a: pd.DataFrame, b: pd.DataFrame) -> int:
    """Differing entries of two outputs, columns by abbreviated odor name (-1 if their shapes, KCs or odors differ)."""
    a, b = H.abbrev_columns(a), H.abbrev_columns(b)
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return -1
    ia, ib = a.index.get_level_values(H.KC_ID_LEVEL), b.index.get_level_values(H.KC_ID_LEVEL)
    if not np.array_equal(np.asarray(ia).astype(str), np.asarray(ib).astype(str)):
        return -1
    return int((a.to_numpy(dtype=float) != b.to_numpy(dtype=float)).sum())


def _rates_by_type(responses: pd.DataFrame) -> Dict[str, float]:
    if H.KC_TYPE_LEVEL not in responses.index.names:
        return {}
    r = responses.astype(float) > 0.5
    return {str(t): float(g.to_numpy().mean()) for t, g in r.groupby(level=H.KC_TYPE_LEVEL)}


def family_counts(run) -> Tuple[int, int]:
    """(APL-off, APL-on) response counts (two or more spikes) of a saved run."""
    return tuple(int((run.conditions[c]['responses'].to_numpy(dtype=float) > 0.5).sum()) for c in ('off', 'on'))


def run_read(arm: str, wiring: str, panel: str, label: str = 'E161') -> dict:
    """One read without claiming or saving: the arm built from the family's saved run on the panel (`start_point`),
    both rates held at that run's own response counts (`family_counts`; E136's `read_targets` beside, from which E134's
    held runs lie up to a response or so), by `hold_arm`, both conditions run with every stage saved (E134's
    `run_stages`, which must give the hold's outputs exactly). Returns dict(out (run_stages'), hold, params, params_off,
    targets (target_off, target_on, fraction_off, fraction_on), read_targets (E136's), fac (`arm_factors`), built,
    start_run, thresholds (per KC, after the last run))."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    with _family_module() as F:
        lock = R.require_lock()
        p0, start = start_point(wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, fac = build_arm(arm, wiring, panel, p0)
    if len(fac['meta']) * orn.shape[1] != size:
        raise RuntimeError(f'{arm} {panel} {wiring}: the family\'s saved run has {size} entries')
    hold = hold_arm(built, p0, targets[:2], size, label=f'{label} {read_tag(arm, panel, wiring)}')
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{arm} {panel} {wiring} {c}: the saved run differs from the hold's outputs")
    mp, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, fac=fac,
                built=built, start_run=start, thresholds=thr, start_params=p0)


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read of one arm on one wiring and panel, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None
    if done or claimed elsewhere; released on failure): `run_read`, saved in `read_dirs` (E134's step-3 layout) with
    <tag>_factors.parquet beside (`arm_factors`' table with each KC's threshold), its row in reads_<host>_<lane>.csv and
    its provenance (H.model_provenance) in provenance_read_<host>_<lane>.json."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E83_cross_wiring_fit as E83
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    tag = read_tag(arm, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    why = identity_waits(wiring, lock)
    if why:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E161 {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    try:
        rr = run_read(arm, wiring, panel)
        out, hold, p, poff, built, fac = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built'], rr['fac']
        t_off, t_on, f_off, f_on = rr['targets']
        spec = ARMS[arm]
        tab = fac['table'].copy()
        tab['threshold'] = rr['thresholds'] if len(rr['thresholds']) == len(tab) else np.nan
        Pp = E83.wiring_parts(wiring)
        wa, wk = arm_weights(spec, Pp['wnorm']['wAPLKC'], Pp['wnorm']['wKCAPL'], fac['breadths'])
        kc_wa = wa.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(tab.index)
        kc_wk = wk.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(tab.index)
        tab['wAPLKC_kc'], tab['wKCAPL_kc'] = kc_wa.to_numpy(), kc_wk.to_numpy()
        info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, spec=asdict(spec),
                    params=p, params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                    hold_form=HOLD_FORM, hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params',
                                                                                        'params_off')},
                    keep=fac['keep'], prepass=fac['prepass'], lock_sha256=lock['sha256'], tag=tag, host=_host(),
                    lane=lane, time=_now(), **{k: v for k, v in built.info.items() if str(k).startswith('e161_')})
        R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
        for d in read_dirs():
            _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        row = dict(tag=tag, arm=arm, part=spec.part, panel=panel, wiring=wiring, hold_form=HOLD_FORM,
                   **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
        for c in R.CONDITIONS:
            resp = out[c]['responses']
            row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                        f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max()),
                        **{f'rate_{c}_{t}': v for t, v in _rates_by_type(resp).items()}})
        thr = tab['threshold'].to_numpy(dtype=float)
        row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
                   read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
                   thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
                   at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
                   thr_max_over_min=float(np.nanmax(thr) / np.nanmin(thr)) if np.isfinite(thr).any() else np.nan,
                   kc_thr_factor_min=float(tab.thr_factor.min()), kc_thr_factor_max=float(tab.thr_factor.max()),
                   apl_factor_cv=float(tab.apl_factor.std() / tab.apl_factor.mean()),
                   wAPLKC_kc_cv=float(tab.wAPLKC_kc.std() / tab.wAPLKC_kc.mean()),
                   wKCAPL_kc_cv=float(tab.wKCAPL_kc.std() / tab.wKCAPL_kc.mean()),
                   breadth_sha256=_sha(tab.breadth.to_numpy()), n_kept=None if fac['keep'] is None else len(fac['keep']),
                   seconds=round(time.time() - t0, 1), host=_host(), lane=lane, time=_now(),
                   threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
                   lock_sha256=lock['sha256'], **_commits())
        F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
        prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                                   params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
        _write_json(prov_path, prov)
        print(f"E161 {tag}: {row['seconds']:.0f} s, rate on {row['rate_on']:.4f} / off {row['rate_off']:.4f}, "
              f"hold x{hold['thr_factor']:.4g} / x{hold['apl_factor']:.4g}", flush=True)
        del rr, built
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def identity_waits(wiring: str, lock: Optional[Mapping] = None) -> Optional[str]:
    """Why a wiring's reads must wait for part I (None if they need not; as E163's `identity_waits`, the rulings of
    16:37, point 3): results/.../identity_<wiring>.json absent, under another lock than the committed one, not exact, or
    without the family's exact check on every panel."""
    rec = _read_json(out_dir() / f'identity_{wiring}.json')
    if not rec:
        return f'part I is not done on {wiring} (no identity_{wiring}.json)'
    lock = lock if lock is not None else require_lock()
    if rec.get('lock_sha256') != lock['sha256']:
        return f'identity_{wiring}.json is under another lock'
    if rec.get('exact') is not True:
        return f'the identity on {wiring} is not exact (outcome (z): its reads stop)'
    fam = rec.get('family') or {}
    missing = [p for p in PANELS if p not in fam or any(v != 0 for v in (fam[p].get('differ') or {'x': 1}).values())]
    if missing:
        return f'the identity on {wiring} has no exact check of the family on {missing}'
    return None


def wirings_of(which: str) -> Tuple[str, ...]:
    """'T', 'S' or 'all' as wiring labels (E136's)."""
    from experiments import E136_stage_population_fit as F
    return {'T': F.T_WIRINGS, 'S': F.S_WIRINGS, 'all': F.WIRINGS}[which]


def planned_reads(arms: Sequence[str], wirings: Sequence[str]) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) in a forward lane's order: per arm, per wiring, the four panels (one read of the entry)."""
    bad = [a for a in arms if a not in ARMS]
    if bad:
        raise ValueError(f'unknown arms {bad}')
    return [(a, p, w) for a in arms for w in wirings for p in PANELS]


def part_read(lane: str, arms: Sequence[str], wirings: Sequence[str], reverse: bool = False,
              reclaim: bool = False) -> None:
    """A lane of reads: every planned read (`planned_reads`; reversed with `reverse`) not done or claimed elsewhere;
    DL's reads are skipped while dl_choice.json is not written, and a wiring's reads while its identity is not exact
    (`identity_waits`: P1, P2 and M1 before part S)."""
    lock = require_lock()
    jobs = planned_reads(arms, wirings)
    waits = {w: identity_waits(w, lock) for w in dict.fromkeys(w for _, _, w in jobs)}
    for w, why in waits.items():
        if why:
            print(f'E161 {w}: its reads are skipped, {why}', flush=True)
    for a, p, w in (jobs[::-1] if reverse else jobs):
        if waits[w]:
            continue
        if ARMS[a].thr_power == 'dl':
            try:
                dl_power()
            except RuntimeError as e:
                print(f'E161 {read_tag(a, p, w)}: skipped, {e}', flush=True)
                continue
        read(a, w, p, lane, reclaim, set(reads_table().tag))


# ---------------------------------------------------------------------------
# part I, the identity

def onepass_check(wiring: str) -> dict:
    """The odors on hand in one APL-off pass against each panel's own pass of the base (0 differing counts expected);
    the APL16 columns against the family's breadth is `on_hand_counts`' own check."""
    from experiments import E134_population_baseline as B
    from pyolfsysm.mb_model import make_fixed_param_kc_simulator
    s_all = on_hand_counts(wiring)
    st = on_hand()[1].set_index('key')
    init, kws, _ = _base(wiring)
    rec = {}
    for p in ('megamat', 'validation2', 'mixtures'):
        x = B.panel_input(p)
        sim, _ = make_fixed_param_kc_simulator(x, initial_params=init, **kws)
        _, s = sim(dict(init, **APL_OFF))
        del sim
        gc.collect()
        keys = [f'{c[0]}|{c[1]}' for c in x.columns]
        od = s.columns.get_level_values('odor') if isinstance(s.columns, pd.MultiIndex) else s.columns
        col_of = {str(c[1]): f'{c[0]}|{c[1]}' for c in x.columns}
        s = s.astype(float)
        s.columns = [col_of[str(o)] for o in od]
        mine = s_all[[k for k in s.columns]]
        rec[p] = dict(n_stimuli=len(keys), differ=int((mine.to_numpy() != s.to_numpy()).sum()),
                      same_kcs=bool(np.array_equal(np.asarray(mine.index.get_level_values(H.KC_ID_LEVEL)).astype(str),
                                                   np.asarray(s.index.get_level_values(H.KC_ID_LEVEL)).astype(str))),
                      in_table=all(k in st.index for k in keys))
    rec['apl16_breadth'] = 'equal (checked when the counts were made)'
    rec['exact'] = all(v['differ'] == 0 and v['same_kcs'] and v['in_table'] for k, v in rec.items()
                       if isinstance(v, dict))
    return rec


def part_identity(wiring: str = 'real', panels: Sequence[str] = PANELS) -> dict:
    """Part I: on one wiring, the odors on hand in one pass (`onepass_check`), then the family through the arms' path
    (arm F: `run_read`) on each of `panels` against its saved run (`start_point`): 0 differing spike counts and responses
    with APL on and off, both holds at factor 1; and the arms' factors at exponent 0 and power 0 (K0's APL->KC weights
    the base's exactly, a threshold factor of power 0 exactly 1). results/.../identity_<wiring>.json; RuntimeError if
    anything differs."""
    from experiments import E83_cross_wiring_fit as E83
    t0 = time.time()
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=require_lock()['sha256'], hold_form=HOLD_FORM, **_commits())
    t1 = time.time()
    rec['onepass'] = onepass_check(wiring)
    rec['onepass']['seconds'] = round(time.time() - t1, 1)
    rec['family'] = {}
    for p in panels:
        t1 = time.time()
        rr = run_read('F', wiring, p, label='E161 identity')
        saved = rr['start_run']
        chk = {}
        for c in ('on', 'off'):
            for k in ('spike_counts', 'responses'):
                chk[f'{c}_{k}'] = _differ(rr['out'][c][k], saved.conditions[c][k])
        n = int(rr['out']['on']['spike_counts'].size)
        rec['family'][p] = dict(saved=saved.tag, source=saved.source, entries_per_condition=n, differ=chk,
                                thr_factor=rr['hold']['thr_factor'], apl_factor=rr['hold']['apl_factor'],
                                n_sims=rr['hold']['n_sims'], targets=list(rr['targets'][:2]),
                                read_targets=[int(x) for x in rr['read_targets'][:2]],
                                params_equal_start=rr['params'] == rr['start_params'],
                                seconds=round(time.time() - t1, 1))
        del rr
        gc.collect()
    Pp = E83.wiring_parts(wiring)
    fam = Pp['breadth'].astype(float)
    wa0, _ = arm_weights(ARMS['K0'], Pp['wnorm']['wAPLKC'], Pp['wnorm']['wKCAPL'], {'family': fam})
    rec['k0_weights_are_base'] = bool(np.array_equal(wa0.to_numpy(), Pp['wnorm']['wAPLKC'].to_numpy()))
    rec['power0_is_one'] = bool((power_factor(kc_meta(wiring)['W'], 0.0) == 1.0).all())
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = bool(rec['onepass']['exact'] and rec['k0_weights_are_base'] and rec['power0_is_one']
                        and all(all(v == 0 for v in f['differ'].values()) and f['thr_factor'] == 1.0
                                and f['apl_factor'] == 1.0 for f in rec['family'].values()))
    _write_json(out_dir() / f'identity_{wiring}.json', rec)
    if not rec['exact']:
        raise RuntimeError(f'the identity fails: {json.dumps(rec, default=_json_default)}')
    return rec


# ---------------------------------------------------------------------------
# the score (E139's classes on the wirings each arm is read on; E160's co-response)

def lock_reads() -> pd.DataFrame:
    """`reads_table`'s rows read under the committed lock (lock_sha256 its sha256): the only rows the score reads."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == require_lock()['sha256']].reset_index(drop=True)


def load_variant_run(pt, claw_after: bool = False):
    """The run of an arm's read for E136's score functions (E136's `ReadPoint` with the arm as its arm), None if absent
    or read under another lock than the committed one."""
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.panel, pt.wiring), dirs=read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def register_arms(F, arms: Sequence[str]) -> None:
    """Registers each arm with E136's score functions (`register_variant`, loader `load_variant_run`)."""
    for a in arms:
        F.register_variant(a, load_variant_run)


def pick_dl(values: Mapping[str, float]) -> Optional[str]:
    """The D arm of DL_FROM with the lowest value among those in `values` (the held ones), an exact tie to the first in
    DL_FROM's order (D1); None when none is held."""
    arm = None
    for a in DL_FROM:
        if a in values and (arm is None or values[a] < values[arm]):
            arm = a
    return arm


def choose_dl() -> dict:
    """DL's power (the lock's rule): among the D arms of DL_FROM whose megamat reads are held on every T wiring
    (`holds_failed`, on reads of the committed lock), the one with the lower mean over T of the megamat stage error on
    strength by odor against all flies (E136's `score_megamat`, half None); an exact tie goes to D1; with neither held
    DL is not read (arm None). dl_choice.json. RuntimeError while a megamat read of a D arm on T is missing."""
    from experiments import E136_stage_population_fit as Fm
    reads = lock_reads()
    with _family_module() as F:
        register_arms(F, DL_FROM)
        stages = tuple(F.LOSS_STAGES)
        vals, failed = {}, {}
        for a in DL_FROM:
            have = set(reads.tag)
            missing = [w for w in F.T_WIRINGS if read_tag(a, 'megamat', w) not in have]
            if missing:
                raise RuntimeError(f'{a} is not read on megamat on {missing}')
            mt = reads[(reads.arm == a) & (reads.panel == 'megamat') & reads.wiring.isin(F.T_WIRINGS)]
            failed[a] = holds_failed(a, mt, F.HOLD_TOL)
            if failed[a]:
                continue
            sc = F.score_megamat(a, stages, None, F.T_WIRINGS)
            if sc is None:
                raise RuntimeError(f'{a} is not read on megamat on every T wiring')
            vals[a] = float(np.mean([sc[f'stage_error_{w}'] for w in F.T_WIRINGS]))
    arm = pick_dl(vals)
    rec = dict(arm=arm, power=None if arm is None else float(ARMS[arm].thr_power), values=vals, holds_failed=failed,
               why=None if arm is not None else 'neither D arm is held on every T wiring: DL is not read',
               rule=require_lock()['dl']['rule'], lock_sha256=require_lock()['sha256'], host=_host(), time=_now(),
               **{k: v for k, v in Fm._commits().items()})
    _write_json(out_dir() / 'dl_choice.json', rec)
    return rec


def require_e160_lock() -> dict:
    """E160's lock (the co-response and its error), which the score's co-response waits on; RuntimeError ('waiting on
    E160: ...') while E160's `require_lock` refuses (PermissionError before its committed lock)."""
    from experiments import E160_coresponders as E160
    try:
        return E160.require_lock()
    except (NotImplementedError, PermissionError) as e:
        raise RuntimeError(f'waiting on E160: {e}') from e


# the co-response's readings (E160's EXPLORING) and the input each reads
CO_READINGS: Dict[str, str] = {'megamat/kc_soma': 'megamat', 'apl16/on': 'apl16', 'apl16/off': 'apl16',
                               'validation2/k': 'validation2'}
# "moves the co-response toward the flies" at a reading: on this many of the eight wirings
CO_MOVES_ON = 6
# the read panels' keys of the co-response readings the "free on the gate" class reads
CO_GATE_READINGS: Tuple[str, ...] = ('megamat/kc_soma', 'validation2/k')
WITHOUT_ODOR = 'aa'
# the flies' aa entry at megamat's somata (the entry's (g), E140)
AA_FLIES = 1.35


def arm_wirings(arm: str, reads: Optional[pd.DataFrame] = None) -> Tuple[str, ...]:
    """The wirings an arm is read on with all four panels: all eight, else T, else () (incomplete)."""
    from experiments import E136_stage_population_fit as F
    have = set((reads if reads is not None else reads_table()).tag)
    for ws in (F.WIRINGS, F.T_WIRINGS):
        if all(read_tag(arm, p, w) in have for p in PANELS for w in ws):
            return tuple(ws)
    return ()


def holds_failed(arm: str, reads: pd.DataFrame, tol: float) -> List[str]:
    """An arm's reads whose hold ended at a bracket's bound or whose rate is more than `tol` (relative) from its
    target (E139's rule), as tags."""
    bad = []
    for r in reads[reads.arm == arm].itertuples():
        miss = [abs(float(getattr(r, f'rate_{c}')) - float(getattr(r, f'frac_{c}_target')))
                / float(getattr(r, f'frac_{c}_target')) for c in ('on', 'off')]
        if str(r.at_bound_thr).lower() in ('true', '1', '1.0') or str(r.at_bound_apl).lower() in ('true', '1', '1.0') \
                or not max(miss) <= tol:
            bad.append(str(r.tag))
    return bad


def coresponse(run, reading: str, wiring: str) -> dict:
    """E160's co-response of a saved run (one wiring) at a soma reading and its error in one-fly units, as E160's lock
    fixes them: E160's `run_coresponse(run, reading, wiring)` (a dict with 'value' and 'error', and 'flies_max_error',
    the most atypical fly's error, where E160 gives it; built on E160's `model_values(run, reading, wiring)`,
    `matched_criterion`, `co_response`, `flies_of` and `one_fly_error` as its lock reads them). The hook E161's score
    waits on: RuntimeError until E160's lock is written and E160 gives `run_coresponse`. Beside, at matched response
    rates through E160's part-M path (the rulings of 16:37, edit 3): 'matched_value', 'matched_error' (the same one-fly
    units), 'matched_flies_max_error' and 'matched_attained_minus_fly'."""
    from experiments import E160_coresponders as E160
    require_e160_lock()
    fn = getattr(E160, 'run_coresponse', None)
    if fn is None:
        raise RuntimeError("waiting on E160: it gives no run_coresponse(run, reading, wiring) yet")
    try:
        rec = dict(fn(run, reading, wiring))
        # beside, at matched response rates through E160's part-M path (`model_stats` of `model_values` under the
        # reading of record), as E163's `coresponse_rows`
        row, _ = E160.model_stats(E160.model_values(run, reading, wiring), reading, E160.RECORD_READING)
    except (NotImplementedError, PermissionError) as e:
        raise RuntimeError(f'waiting on E160: {e}') from e
    rec.update(matched_value=float(row['matched_value']), matched_error=float(row['matched_error']),
               matched_flies_max_error=float(row['flies_atyp'] / row['flies_unit']),
               matched_attained_minus_fly=float(row['matched_attained_minus_fly']))
    return rec


def coresponse_table(F, names: Sequence[str], wirings_of: Mapping[str, Sequence[str]]) -> Tuple[pd.DataFrame, str]:
    """Each name's co-response at every reading of CO_READINGS on its wirings (`coresponse`): rows name, reading,
    wiring, value, error (and E160's other fields); (empty table, why) while it waits on E160."""
    rows = []
    try:
        for v in names:
            for reading, panel in CO_READINGS.items():
                for w in wirings_of[v]:
                    run = F.load_read(F.ReadPoint(v, panel, w, None))
                    if run is None:
                        continue
                    rows.append(dict(coresponse(run, reading, w), name=v, reading=reading, wiring=w))
    except RuntimeError as e:
        return pd.DataFrame(), str(e)
    return pd.DataFrame(rows), 'read'


def failed_wirings(failed_tags: Sequence[str]) -> set:
    """The wirings of failed holds' read tags ('<arm>_<panel>_<wiring>'), on any panel."""
    return {str(t).rsplit('_', 1)[1] for t in failed_tags}


def coresponse_classes(co: pd.DataFrame, arm: str, family: str, failed: Sequence[str] = (), value: str = 'error',
                       flies: str = 'flies_max_error', wirings: Optional[Sequence[str]] = None) -> dict:
    """The co-response classes of an arm against the family (the entry's, read on the error's absolute value as ruled,
    point 10, with E163's point 15 as the rulings of 16:37 take it: a wiring in `failed`, one where a hold of any of the
    arm's reads failed, counts as not fallen and is listed), per reading of CO_READINGS: the per-wiring changes of
    |error| (`value`: 'error' of record, 'matched_error' at matched response rates), the family's spread over its
    wirings (the SD of its |error|), 'moves_toward' (|error| falls by more than that spread on CO_MOVES_ON of the eight
    wirings), 'moves_toward_on_T' (on every T wiring, beside), 'moved_beyond_spread_T' (the mean change over T beyond the
    spread either way, which sends an arm to S), 'at_the_flies' (the arm's mean |error| inside the most atypical fly's,
    `flies`). The same as E163's `coresponse_classes` on the same table (tested)."""
    from experiments import E136_stage_population_fit as F
    out = {}
    if not len(co) or value not in co.columns:
        return out
    bad = set(failed)
    for reading in CO_READINGS:
        f = co[(co.name == family) & (co.reading == reading)].set_index('wiring')
        a = co[(co.name == arm) & (co.reading == reading)].set_index('wiring')
        if wirings is not None:
            a = a[a.index.isin(list(wirings))]
        if not len(f) or not len(a):
            continue
        fa, aa = f[value].abs(), a[value].abs()
        spread = float(fa.std(ddof=1)) if len(fa) > 1 else np.nan
        ch = {w: float(aa[w] - fa[w]) for w in aa.index if w in fa.index}
        fell = {w: bool(c < -spread and w not in bad) for w, c in ch.items()}
        t = [ch[w] for w in F.T_WIRINGS if w in ch]
        rec = dict(changes=ch, spread=spread, n_wirings=len(ch), n_fall=int(sum(fell.values())),
                   failed_wirings=sorted(bad & set(ch)),
                   moves_toward=bool(len(ch) == len(F.WIRINGS) and sum(fell.values()) >= CO_MOVES_ON),
                   moves_toward_on_T=bool(len(t) == len(F.T_WIRINGS) and all(fell.get(w) for w in F.T_WIRINGS)),
                   moved_beyond_spread_T=bool(len(t) == len(F.T_WIRINGS) and abs(np.mean(t)) > spread),
                   arm_mean_abs_error=float(aa.mean()), base_mean_abs_error=float(fa.mean()))
        if flies in a.columns:
            rec['at_the_flies'] = bool(rec['arm_mean_abs_error'] <= float(a[flies].abs().max()))
        out[reading] = rec
    return out


def coresponse_near_ties(record: Mapping, matched: Mapping) -> Dict[str, bool]:
    """Per reading read both ways, whether a co-response class ('moves_toward', 'moves_toward_on_T', 'at_the_flies')
    differs between the reading of record and matched response rates (a near-tie, rule 5; E163's)."""
    keys = ('moves_toward', 'moves_toward_on_T', 'at_the_flies')
    return {r: bool(any(record[r].get(k) != matched[r].get(k) for k in keys if k in record[r] or k in matched[r]))
            for r in record if r in matched}


def free_on_the_gate(co_classes: Mapping, gate: Mapping, failed: Sequence[str]) -> Tuple[bool, List[str]]:
    """"Free on the gate" (the entry's, the rulings of 16:37): the arm moves the co-response toward the flies at
    megamat's and validation2's baseline somata (CO_GATE_READINGS, `co_classes`) and raises neither the megamat stage
    error nor any stage or held-out panel by more than its spread (`gate`: E136's `classify` record); never with a
    failed hold. Returns (whether, what it failed on)."""
    why = []
    if failed:
        why.append('a failed hold: ' + ', '.join(failed))
    for r in CO_GATE_READINGS:
        if not (co_classes.get(r) or {}).get('moves_toward'):
            why.append(f'does not move the co-response toward the flies at {r}')
    if (gate.get('megamat') or {}).get('worse_than_spread'):
        why.append('the megamat stage error rises by more than its spread')
    if gate.get('stage_worse'):
        why.append('a stage rises by more than its spread: ' + ', '.join(gate['stage_worse']))
    if gate.get('panel_worse'):
        why.append('a held-out panel is worse by more than its spread: ' + ', '.join(gate['panel_worse']))
    return (not why and bool(co_classes)), why


def aa_entries(F, name: str, wirings: Sequence[str]) -> Optional[pd.DataFrame]:
    """aa's entry at megamat's somata (the entry's (g)): E138's `odor_entries` of the name's megamat runs on `wirings`
    against all flies (as E136's `stage_without_odor` reads them, rows per wiring and 'common'), aa's rows: the model's
    and the flies' rate and mean entries, the view's error with and without aa's entry. None while a run is missing."""
    from experiments import E138_strength_by_odor_entries as E138
    from kcq import stage_readings as R
    runs = F.megamat_runs(name, wirings, None)
    if runs is None:
        return None
    flies = F.Flies(None, ['kc_soma'])
    lock = R.require_lock()
    pops = [R.read_run(runs[w], stages=['kc_soma'], lock=lock, flies=flies.cache, seed_index=F.seed_index(w)
                       ).populations[('kc_soma', F.PANEL, 'on')] for w in wirings]
    ref = flies.reference('kc_soma', list(pops[0].values.columns))
    ent = E138.odor_entries(pops, ref, names=list(wirings))
    ent = ent[ent['odor'].astype(str) == WITHOUT_ODOR].copy()
    ent.insert(0, 'name', name)
    return ent.reset_index(drop=True)


# K0's pattern of sharing: the readings (E152's names) and the input each reads (rulings, point 11)
PATTERN_READINGS: Dict[str, str] = {'megamat/kc_soma': 'megamat', 'validation2/k': 'validation2'}


def _held_indices(F) -> List[int]:
    """E136's held-out half of megamat's soma flies as indices among E150's megamat soma flies (E154's `reread` half)."""
    from experiments import E152_odor_sampling as P
    held = F.fly_halves(stages=['kc_soma'])['kc_soma']['held']
    allf = [str(x) for x in P.E150.panel_flies(P.READINGS['megamat/kc_soma'].key)]
    return [allf.index(str(n)) for n in held]


def pattern_of_sharing(F, name: str, wirings: Sequence[str], half: Optional[Sequence[int]] = None,
                       readings: Sequence[str] = tuple(PATTERN_READINGS)) -> pd.DataFrame:
    """The pattern of sharing of a name's reads (E154's pattern term: `reread_split`, `split_terms` on the read's own
    sharing views) at megamat's somata and validation2's baseline somata, against all flies (or `half`, indices of the
    reading's flies, at megamat): rows name, reading, wiring, half, pattern, level, sharing, strength. A missing read is
    left out."""
    from experiments import E152_odor_sampling as P
    from experiments import E154_sharing_level_pattern as E154
    rows = []
    for reading in readings:
        panel = PATTERN_READINGS[reading]
        od = list(P.reading_odors(reading))
        for w in wirings:
            run = F.load_read(F.ReadPoint(name, panel, w, None))
            if run is None:
                continue
            hv = half if reading.startswith('megamat/') else None
            r = E154.reread_split(run, w, reading, od, half=hv)
            rows.append(dict(name=name, reading=reading, wiring=w, half='all' if hv is None else 'e136_held',
                             **{k: float(r[k]) if r.get(k) is not None else np.nan
                                for k in ('pattern', 'level', 'sharing', 'strength')}))
    return pd.DataFrame(rows)


def k0_off_its_panel(F, k0: Mapping, spreads: Mapping[str, float], pat: pd.DataFrame, pat_spreads: Mapping[str, float],
                     co: Mapping) -> dict:
    """"The weighting does nothing off its panel" (the entry's, rulings point 11): K0 within the family's spread at
    megamat's and validation2's baseline somata on strength (the class's comparisons), on the pattern of sharing
    (`pattern_of_sharing`, the mean change over K0's wirings against the family's spread in that error) and on the
    co-response (its |error|); 'not read' unless all three are read at both, never given on fewer."""
    soma = k0['stages'].get('kc_soma', {})
    v2 = k0['panels'].get('validation2/validation2/on', {})
    strength = dict(megamat=bool(soma.get('complete') and abs(soma['change']) <= spreads['kc_soma']),
                    validation2=bool(v2.get('complete') and abs(v2['change']) <= spreads['validation2/validation2/on']))
    pattern = {}
    if len(pat):
        for reading in PATTERN_READINGS:
            a = pat[(pat.name == 'K0') & (pat.reading == reading) & (pat.half == 'all')].set_index('wiring').pattern
            f = pat[(pat.name == F.FAMILY) & (pat.reading == reading) & (pat.half == 'all')].set_index('wiring').pattern
            ws = [w for w in a.index if w in f.index]
            if ws:
                ch = float(np.mean([a[w] - f[w] for w in ws]))
                pattern[reading] = dict(change=ch, spread=pat_spreads.get(reading), n_wirings=len(ws),
                                        within=bool(abs(ch) <= pat_spreads.get(reading, np.nan)))
    corr = {r: x for r, x in co.items() if r in CO_GATE_READINGS}
    co_within = {r: bool(abs(np.mean(list(x['changes'].values()))) <= x['spread']) for r, x in corr.items()}
    readings = dict(strength=strength, pattern_of_sharing=pattern, coresponse=co_within)
    complete = len(pattern) == len(PATTERN_READINGS) and len(co_within) == len(CO_GATE_READINGS)
    if not complete:
        return dict(cls='not read', readings=readings)
    ok = all(strength.values()) and all(x['within'] for x in pattern.values()) and all(co_within.values())
    return dict(cls=bool(ok), readings=readings)


def apl_off_check(arm: str, reads: pd.DataFrame, wirings: Sequence[str]) -> dict:
    """APL off, the family's (the rulings of 16:37, point 3, E162's point 1): for an arm with no threshold factor (K0,
    KP1, KP2, B1, B2, T1, T2, T3: they change only weights to or from APL, which APL off silences), every read's hold has
    a threshold factor of exactly 1 and its APL-off spike counts and responses differ in 0 entries from the family's
    saved run on that panel and wiring (`start_point`). Returns dict(apl_off_is_family, n_reads, failures); None for
    an arm with a threshold factor."""
    if ARMS[arm].thr_form is not None:
        return dict(apl_off_is_family=None, why='the arm has a threshold factor')
    from experiments import E136_stage_population_fit as F
    fails, n = [], 0
    for w in wirings:
        for panel in PANELS:
            tag = read_tag(arm, panel, w)
            r = reads[reads.tag == tag]
            run = load_variant_run(F.ReadPoint(arm, panel, w, None))
            if not len(r) or run is None:
                fails.append(dict(tag=tag, why='read missing'))
                continue
            n += 1
            if float(r.thr_factor.iloc[-1]) != 1.0:
                fails.append(dict(tag=tag, why=f'threshold factor {float(r.thr_factor.iloc[-1])!r}'))
            _, fam = start_point(w, panel)
            d = {k: _differ(run.conditions['off'][k], fam.conditions['off'][k]) for k in ('spike_counts', 'responses')}
            if any(v != 0 for v in d.values()):
                fails.append(dict(tag=tag, why=f'APL off differs from the family: {d}'))
    return dict(apl_off_is_family=not fails, n_reads=n, failures=fails,
                note="the APL-off runs are the family's by construction (both APL output scales 0)")


def kp_changed_shares(names: Sequence[str], wirings_of: Mapping[str, Sequence[str]]) -> pd.DataFrame:
    """Per KP draw and wiring, the share of KCs whose breadth the draw changed (its factors table's breadth against
    the family's, E83's `wiring_parts`)."""
    from experiments import E83_cross_wiring_fit as E83
    rows = []
    for a in names:
        if a not in KP_DRAWS:
            continue
        for w in wirings_of.get(a, ()):
            f = None
            for p in PANELS:
                for d in read_dirs():
                    q = Path(d) / f'{read_tag(a, p, w)}_factors.parquet'
                    if q.exists():
                        f = pd.read_parquet(q)
                        break
                if f is not None:
                    break
            if f is None:
                continue
            fam = E83.wiring_parts(w)['breadth'].astype(float).reindex(f.index)
            rows.append(dict(arm=a, draw=KP_DRAWS[a], wiring=w, n_kcs=len(f),
                             share_changed=float((f.breadth.to_numpy() != fam.to_numpy()).mean())))
    return pd.DataFrame(rows)


# the letter's arms (the rulings of 16:37, point 1): the gain arms carry it; K0 and KP are controls, classed and
# tabled beside with (e)
GAIN_ARMS: Tuple[str, ...] = ('B1', 'B2', 'T1', 'T2', 'T3', 'H1', 'H2', 'D1', 'D2', 'DL')
CONTROL_ARMS: Tuple[str, ...] = ('K0', 'KP1', 'KP2')
# the three readings of the letter: of record, at matched response rates, under the all-flies spreads (rule 5)
LETTER_KEYS: Dict[str, Tuple[str, str, str]] = {
    'record': ('cls', 'free_on_the_gate', 'moves_toward'),
    'matched': ('cls', 'free_on_the_gate_matched', 'moves_toward_matched'),
    'all_flies_spreads': ('cls_all_flies_spreads', 'free_on_the_gate_all_flies_spreads', 'moves_toward'),
}


def gain_letter(classes: Mapping[str, Mapping], identity_failed: bool, waits: Sequence[str] = (),
                reading: str = 'record') -> dict:
    """The entry's letter over the gain arms (the rulings of 16:37, point 1 and edit 4), by E163's `outcome_letter`:
    (z) if an identity is not exact or every gain arm read is not held (its holds failing on two or more T wirings);
    no letter while anything in `waits` (the co-response not read, a gain arm's T reads missing, an arm waiting on part
    S); no letter, 'a planner is asked', if no gain arm is counted; otherwise the first of (a) to (d) over the gain arms
    counted: held, with no failed hold, APL off the family's where it has no threshold factor. `reading`: LETTER_KEYS'
    reading of the class, "free on the gate" and "moves the co-response" (at megamat's somata). The controls never
    enter. Returns dict(letter, why, reading, counted, carrying, and for (c) what each moving arm's "free on the gate"
    failed on)."""
    from experiments.E163_claw_forms import outcome_letter
    ck, fk, mk = LETTER_KEYS[reading]
    have = [a for a in GAIN_ARMS if a in classes]
    held = [a for a in have if classes[a].get('held')]
    counted = [a for a in held if not classes[a].get('holds_failed') and classes[a].get('apl_off_is_family') is not False]
    rec = dict(reading=reading, gain_arms=list(GAIN_ARMS), read=have, held=held, counted=counted, carrying=[])
    if identity_failed:
        return dict(rec, letter='z', why='an identity record is not exact')
    if waits:
        return dict(rec, letter=None, why='; '.join(waits))
    if have and not held:
        return dict(rec, letter='z', why='every gain arm is not held (its holds fail on two or more T wirings)')
    if not counted:
        return dict(rec, letter=None, why='no gain arm is counted: no letter, a planner is asked')
    view = {a: dict(cls=classes[a].get(ck), free_on_the_gate=classes[a].get(fk), moves_toward=classes[a].get(mk))
            for a in counted}
    letter = outcome_letter(False, view)
    carry = {'a': [a for a in counted if view[a]['cls'] == 'holds'],
             'b': [a for a in counted if view[a]['free_on_the_gate']],
             'c': [a for a in counted if view[a]['moves_toward']], 'd': []}[letter]
    rec.update(letter=letter, why='', carrying=carry)
    if letter == 'c':
        rec['c_free_on_the_gate_failed_on'] = {a: classes[a].get(f'{fk}_failed_on') for a in carry}
    return rec


def realism_rows(reads: pd.DataFrame, arm: str) -> dict:
    """The realism the entry names for every arm, from its reads' rows: the largest ratio of the largest to the smallest
    KC threshold, the spreads (CV over KCs) of the weights to and from APL, the largest spike counts, the response rates
    by KC type and the gamma KCs' response rate over the alpha/beta KCs' with APL on (the entry's (i)), per panel."""
    r = reads[reads.arm == arm]
    out = {}
    for p, g in r.groupby('panel'):
        rec = dict(thr_max_over_min=float(g.thr_max_over_min.max()), wAPLKC_kc_cv=float(g.wAPLKC_kc_cv.mean()),
                   wKCAPL_kc_cv=float(g.wKCAPL_kc_cv.mean()), max_count_on=float(g.max_count_on.max()),
                   max_count_off=float(g.max_count_off.max()))
        for c in ('on', 'off'):
            rec.update({k: float(g[k].mean()) for k in g.columns if k.startswith(f'rate_{c}_')})
        ga, gb = [k for k in g.columns if k == 'rate_on_g'], [k for k in g.columns if k == 'rate_on_ab']
        if ga and gb:
            rec['gamma_over_ab_on'] = float((g[ga[0]] / g[gb[0]]).mean())
        out[str(p)] = rec
    return out


# ---------------------------------------------------------------------------
# the rulings of 2026-12-03 16:37 before the first score (notes/E161_rulings.md, "Before the first score: reading alike
# with E160 and E163", and its Section 5 edits, notes/E161_rulings_edits.md), a record of their own; the lock stands
# byte for byte (its sha256 selects the reads)

SCORE_RULINGS_COPY = H.HERE / 'experiments' / 'E161_rulings.json'
SCORE_RULINGS_NAME = 'rulings.json'
SCORE_RULINGS_NOTES: Tuple[str, ...] = ('notes/E161_rulings.md', 'notes/E161_rulings_edits.md')
SCORE_RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 16:37'
SCORE_RULINGS: Dict[str, object] = dict(
    source=("notes/E161_rulings.md, 'Before the first score: reading alike with E160 and E163' (planned by "
            + SCORE_RULINGS_PLANNER + "; after parts B and T were read and before any arm's value was read or scored), "
            "and its Section 5 edits, notes/E161_rulings_edits.md (applied verbatim by viki), applied by viki's code "
            "subagent"),
    lock=("the lock stands byte for byte (sha256 58257992...); its sha256 selects the reads; this record is never the "
          "lock; no class, outcome or threshold of the entry changes"),
    points={
        '1': ("the classes and the letter made precise: 'moves the co-response toward the flies' on |error| by E160's "
              "reading of record, the spread the SD over the family's eight wirings of its |error| at that reading, a "
              "wiring where the hold of any of the arm's four reads failed counted as not fallen (E163's point 15); "
              "matched response rates beside (E160's reading at each fly's response rate), the same classes under "
              "them, a class that differs a near-tie; 'free on the gate' at megamat's and validation2's baseline "
              "somata by the reading of record, never with a failed hold; an arm with a failed hold has no class, one "
              "whose holds fail on two or more T wirings stops; (z) is the experiment's letter only where an identity "
              "fails or every gain arm stops; (c) and (d) read 'moves the co-response' at megamat's somata, "
              "validation2's baseline somata and the APL16 readings beside; the letter the first of (a) to (d) over "
              "the gain arms without a failed hold (B1, B2, T1, T2, T3, H1, H2, D1, D2, and DL where read) by E163's "
              "rule, K0 and KP controls classed and tabled with (e); given again at matched rates and under the "
              "all-flies spreads, a differing letter a near-tie; none while an arm waits on part S; if no gain arm is "
              "left without a failed hold, a planner is asked"),
        '2': ("the confirming read of (a) and (b): once, after the final score, only for a letter (a) or (b) and the "
              "arms that carry it, at validation2's sets i and j and the control mixtures, with committed claims "
              "first (experiments/E161_claims.json); not opened by this record (edits 8 to 10 wait for such a letter)"),
        '3': ("the rulings' record a file of its own; APL off for K0, KP1, KP2, B1, B2, T1, T2, T3 checked as the "
              "family's (the hold's threshold factor 1, 0 differing APL-off counts) and tabled as the family's, a "
              "failure the builder's for a planner; reads refuse a wiring whose identity is not exact (P1, P2, M1 "
              "before part S); rule 2 (E160's (e)) named beside every letter, no choice rests on the co-response; not "
              "taken over: E163's point 9, E160's four-wiring minimum, E162's start and targets, E163's point 13"),
    },
    edits={
        'applied_before_the_first_score': [
            "1. the rulings' record: experiments/E161_rulings.json and results/E161_kc_specific_gains/rulings.json, the "
            "same bytes, both notes' sha256 and the lock's; require_rulings; part_score refuses without it and writes "
            "its sha256 into classes.json and provenance_score.json",
            "2. failed holds (E163's point 15): coresponse_classes takes the arm's failed wirings (holds_failed's tags, "
            "any panel), not counted as fallen and listed; free_on_the_gate False with any failed hold; per arm 'held' "
            "(holds failed on fewer than two T wirings), cls 'not held' otherwise",
            "3. matched response rates: each co-response row with matched_value, matched_error, "
            "matched_flies_max_error, matched_attained_minus_fly through E160's part-M path; per arm "
            "coresponse_matched, coresponse_near_ties, free_on_the_gate at matched rates and under the all-flies "
            "spreads; part S's list on the reading of record, an arm moved on T at matched rates only named beside",
            "4. the letter: GAIN_ARMS and CONTROL_ARMS; per arm moves_toward of record at megamat/kc_soma; letter by "
            "E163's outcome_letter over the gain arms with no failed hold; 'z' where an identity record is not exact "
            "or every gain arm is not held; None with its reason while the co-response is not read, a gain arm's T "
            "reads are missing (DL unless dl_choice.json says it is not read) or s_arms is not empty; None, a "
            "planner is asked, if no gain arm is counted; letter_matched, letter_all_flies_spreads, letter_near_tie; "
            "the arms that carry it; for (c) what each moving arm's 'free on the gate' failed on; the controls' "
            "classes beside, flagged where one has the class that would carry (a) or (b)",
            "5. APL off: for the arms with no threshold factor, every read's threshold factor 1 and 0 differing APL-off "
            "spike counts and responses against the family's saved run; apl_off_is_family per arm; an arm that fails "
            "gets no class and no part in the letter and is named for a planner",
            "6. tests on planted tables",
            "7. read refuses a wiring whose identity_<wiring>.json is not exact (identity_waits)",
        ],
        'waiting_for_a_final_letter_a_or_b': [
            '8. --part claims', '9. --part confirm', '10. their tests on planted values',
        ],
    },
)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rulings_contents() -> dict:
    """The rulings' record: SCORE_RULINGS, the two notes' sha256 as they stand when it is written, the lock's sha256
    (its own, which selects the reads, and its file's)."""
    notes = {n: _sha256_file(H.shared_dir() / n) for n in SCORE_RULINGS_NOTES}
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, planner=SCORE_RULINGS_PLANNER, ruled='2026-12-03, before the first score',
        rulings=SCORE_RULINGS, notes_sha256=notes, lock_sha256=require_lock()['sha256'],
        lock_file_sha256=_sha256_file(LOCK_PATH), host=_host(), time=_now(), commits=_commits()),
        default=_json_default))


def write_rulings() -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E161_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before the first score."""
    rec = rulings_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    SCORE_RULINGS_COPY.write_text(txt)
    dst = out_dir() / SCORE_RULINGS_NAME
    tmp = dst.with_name(f'.{SCORE_RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, dst)
    return rec


def require_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record (as E163's): experiments/E161_rulings.json committed with no uncommitted change
    (unless not `check_git`), the same bytes as results/.../rulings.json, its rulings the code's SCORE_RULINGS, its lock
    the committed lock; PermissionError otherwise (ValueError for other rulings or another lock). Its sha256 (of the
    file) in 'sha256'. The score refuses without it."""
    from kcq import stage_readings as R
    if not SCORE_RULINGS_COPY.exists():
        raise PermissionError(f'{SCORE_RULINGS_COPY.name}: no rulings record yet (--part rulings, then commit it)')
    if check_git and not R._committed(SCORE_RULINGS_COPY):
        raise PermissionError(f'{SCORE_RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / SCORE_RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != SCORE_RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from {SCORE_RULINGS_COPY.name}')
    rec = json.loads(SCORE_RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(SCORE_RULINGS)):
        raise ValueError("the code's SCORE_RULINGS differ from the committed record")
    if rec.get('lock_sha256') != require_lock(check_git=check_git)['sha256']:
        raise ValueError("the rulings' record is of another lock")
    rec['sha256'] = _sha256_file(SCORE_RULINGS_COPY)
    return rec


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score (part S's and the classes, as scored in E139, at fixed scales: nothing held out, megamat read against
    all its flies): every arm read on all four panels of T (or of all eight wirings) through E136's score functions as a
    registered variant (`register_arms`) against the unrefitted family on the same wirings and flies:
    - the megamat stages per wiring, their means and the wirings' mean views (score_megamat.csv);
    - the held-out panels' KC somata on the measure and on every view (score_panels.csv, score_panels_all_views.csv);
    - the APL16 rows (E136's `apl16_rows`: the APL-effect statistics, the two rho's, the bands) and the APL effect
      through the calibrated readout per wiring (E139's `apl_effect_parts`; score_apl16.csv, score_apl_effect.csv);
    - aa's entry at megamat's somata (score_aa.csv), the co-response (`coresponse_table`, waiting on E160's lock;
      score_coresponse.csv);
    - classes.json: per arm the comparisons on T (E136's `classify` on T, all flies), the class on all eight wirings
      for an arm read there (E136's classes, "no class" where a hold fails or a band is left), the co-response classes,
      "free on the gate", the realism (`realism_rows`); the arms to read on S (s_arms.json: the megamat stage error's or
      the co-response's mean change over T beyond the family's spread), "the weighting does nothing off its panel" (K0),
      B1 against B2. Classes on fewer than the eight wirings are none (the entry's part S).
    As ruled at 16:37 (the rulings' record required, `require_rulings`; its sha256 in classes.json and
    provenance_score.json): the holds (an arm whose holds fail on two or more T wirings 'not held', any failed hold no
    class, never "free on the gate", a failed wiring not fallen); the co-response of record and at matched response
    rates beside, with near-ties; "free on the gate" of record, at matched rates and under the all-flies spreads; APL
    off checked as the family's for the arms with no threshold factor (`apl_off_check`); the letter over the gain arms
    (`gain_letter`) of record, at matched rates and under the all-flies spreads, a differing one a near-tie, the
    controls' classes beside; part S's list on the reading of record, an arm moved at matched rates only named beside."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    rul = require_rulings()
    reads = lock_reads()
    names = [a for a in (arms or [x for v in PART_ARMS.values() for x in v]) if arm_wirings(a, reads)]
    with _family_module() as F:
        gate = F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
        stages = tuple(F.LOSS_STAGES)
        register_arms(F, names)
        ws_of = {F.FAMILY: tuple(F.WIRINGS), **{a: arm_wirings(a, reads) for a in names}}
        allv = [F.FAMILY, *names]
        mrows, mega, g_mega = [], {}, {}
        for v in allv:
            sc = F.score_megamat(v, stages, None, ws_of[v])
            if sc is None:
                continue
            mega[v] = F.megamat_values(sc, stages, ws_of[v])
            base = dict(arm=v, half='all', n_wirings=len(ws_of[v]))
            for w, x in mega[v].items():
                mrows.append(dict(base, wiring=w, **x))
            for lab, ws in (('mean_S', F.S_WIRINGS), ('mean_T', F.T_WIRINGS)):
                if all(w in mega[v] for w in ws):
                    mrows.append(dict(base, wiring=lab, **pd.DataFrame([mega[v][w] for w in ws]).mean().to_dict()))
            mrows.append(dict(base, wiring='common', stage=sc['stage_error'], downstream=sc['stage_error_downstream'],
                              **{s: sc[f'{s}_error'] for s in stages}))
            gs = F.score_megamat(v, stages, None, ws_of[v], views=None)
            if gs is not None:
                g_mega[v] = F.megamat_values(gs, stages, ws_of[v])
        prow = [F.score_panels(v, wirings=ws_of[v]) for v in allv]
        panels = pd.concat([p for p in prow if len(p)], ignore_index=True) if any(len(p) for p in prow) \
            else pd.DataFrame()
        pv = {v: F.panel_values(panels, v) for v in allv}
        g_rows = [F.score_panels(v, views=None, wirings=ws_of[v]) for v in allv]
        g_panels = pd.concat([p for p in g_rows if len(p)], ignore_index=True) if any(len(p) for p in g_rows) \
            else pd.DataFrame()
        g_pv = {v: F.panel_values(g_panels, v) for v in allv}
        def mega_spreads(vals):
            return dict(stage=F._sd(x['stage'] for x in vals.values()),
                        downstream=F._sd(x['downstream'] for x in vals.values()),
                        **{s: F._sd(x[s] for x in vals.values()) for s in stages})
        # the bar (rulings, point 3): megamat's spreads against E136's held-out half, as E136 scored them, on the
        # measure and in the guard; the spreads against all flies beside
        held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS), stages, F.WIRINGS)
        g_held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS, views=None), stages, F.WIRINGS)
        spreads, g_spreads = mega_spreads(held), mega_spreads(g_held)
        spreads_all = mega_spreads(mega.get(F.FAMILY, {}))
        g_spreads_all = mega_spreads(g_mega.get(F.FAMILY, {}))
        for key in F.SCORED_PANELS:
            k = '/'.join(key)
            spreads[k] = spreads_all[k] = F._sd(pv[F.FAMILY].get(key, {}).values())
            g_spreads[k] = g_spreads_all[k] = F._sd(g_pv[F.FAMILY].get(key, {}).values())
        e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
        bar_check = {}
        for mine, theirs in ((spreads, e139.get('spreads') or {}),
                             (g_spreads, (e139.get('beside') or {}).get('spreads_all_views') or {})):
            for k, v in theirs.items():
                if k in mine:
                    bar_check[f"{'measure' if mine is spreads else 'guard'}/{k}"] = abs(float(mine[k]) - float(v))
        bad = {k: d for k, d in bar_check.items() if not d <= 1e-9}
        if bad:
            raise RuntimeError(f"the bar's spreads differ from E139's classes.json by more than 1e-9: {bad}")
        guard = dict(mega=g_mega, panels=g_pv, spreads=g_spreads)
        guard_all = dict(mega=g_mega, panels=g_pv, spreads=g_spreads_all)
        apl_rows, eff_rows, parts = [], [], {}
        for v in allv:
            r = F.apl16_rows(v)
            if len(r):
                apl_rows.append(r.assign(name=v))
            parts[v] = {}
            for w in ws_of[v]:
                run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
                if run is not None:
                    parts[v][w] = E139.apl_effect_parts(E139.run_outputs(run))
                    eff_rows.append(dict(name=v, wiring=w, **parts[v][w]))
        apl = pd.concat(apl_rows, ignore_index=True) if apl_rows else pd.DataFrame()
        realism = {v: F.realism_of(apl[apl.name == v]) if len(apl) else {} for v in allv}
        aa = [aa_entries(F, v, ws_of[v]) for v in allv]
        aa = pd.concat([x for x in aa if x is not None], ignore_index=True) if any(x is not None for x in aa) \
            else pd.DataFrame()
        co, co_status = coresponse_table(F, allv, ws_of)
        # K0's pattern of sharing (rulings, point 11): K0 and the family against all flies, the family's megamat spread
        # against E136's held-out half
        pat, pat_spreads = pd.DataFrame(), {}
        if 'K0' in names:
            pat = pd.concat([pattern_of_sharing(F, F.FAMILY, F.WIRINGS), pattern_of_sharing(F, 'K0', ws_of['K0']),
                             pattern_of_sharing(F, F.FAMILY, F.WIRINGS, half=_held_indices(F),
                                                readings=('megamat/kc_soma',))], ignore_index=True)
            for reading in PATTERN_READINGS:
                hf = 'e136_held' if reading.startswith('megamat/') else 'all'
                x = pat[(pat.name == F.FAMILY) & (pat.reading == reading) & (pat.half == hf)].pattern
                pat_spreads[reading] = F._sd(x) if len(x) == len(F.WIRINGS) else np.nan
        kp = kp_changed_shares(names, ws_of)
        classes, s_arms, s_matched_only = {}, [], []
        for v in names:
            if v not in mega or F.FAMILY not in mega:
                classes[v] = dict(cls='reads missing')
                continue
            on_t = F.classify(v, stages, mega, pv, spreads, realism, {}, None, guard, wirings=F.T_WIRINGS)
            rec = dict(arm=v, spec=asdict(ARMS[v]), role='gain' if v in GAIN_ARMS else 'control',
                       wirings=list(ws_of[v]), on_T=on_t)
            failed = holds_failed(v, reads, F.HOLD_TOL)
            fw = failed_wirings(failed)
            n_failed_t = len(fw & set(F.T_WIRINGS))
            # the holds (point 1, E163's point 15): an arm whose holds fail on two or more T wirings is not held and
            # stops (not read on S); one with any failed hold has no class and is never "free on the gate"
            rec.update(holds_failed=failed, failed_wirings=sorted(fw), n_wirings_failed=len(fw),
                       n_t_wirings_failed=n_failed_t, held=bool(n_failed_t < len(F.T_WIRINGS) / 2),
                       rates_not_held_on_half=bool(n_failed_t >= len(F.T_WIRINGS) / 2))
            # APL off (point 3): the family's for an arm with no threshold factor, checked on the saved reads
            rec['apl_off'] = apl_off_check(v, reads, ws_of[v])
            rec['apl_off_is_family'] = rec['apl_off'].get('apl_off_is_family')
            rec['on_T_all_flies_spreads'] = F.classify(v, stages, mega, pv, spreads_all, realism, {}, None, guard_all,
                                                       wirings=F.T_WIRINGS)
            if len(ws_of[v]) == len(F.WIRINGS):
                c8 = F.classify(v, stages, mega, pv, spreads, realism, {}, None, guard, wirings=F.WIRINGS)
                b8 = F.classify(v, stages, mega, pv, spreads_all, realism, {}, None, guard_all, wirings=F.WIRINGS)
                for c in (c8, b8):
                    if failed:
                        c['reasons'].append('a hold fails: ' + ', '.join(failed))
                        c['cls'] = 'no class'
                    if rec['apl_off_is_family'] is False:
                        c['reasons'].append("APL off is not the family's: the builder's, for a planner")
                        c['cls'] = 'no class'
                rec.update(all_eight=c8, cls=c8['cls'], beside_all_flies_spreads=dict(cls=b8['cls'], record=b8),
                           cls_all_flies_spreads=b8['cls'], near_tie=bool(c8['cls'] != b8['cls']))
            else:
                rec.update(cls=None, cls_all_flies_spreads=None,
                           why_no_class="read on T only (the entry's part S: an arm that moved neither keeps no class)")
            if not rec['held']:
                rec.update(cls='not held', cls_all_flies_spreads='not held',
                           why_no_class=f'holds fail on {n_failed_t} of the T wirings: it stops (point 1)')
            if rec['apl_off_is_family'] is False:
                rec['for_a_planner'] = "APL off is not the family's (point 3): " + json.dumps(rec['apl_off']['failures'])
            # the co-response: of record, and at matched response rates beside (point 1, edits 2 and 3)
            rec['coresponse'] = coresponse_classes(co, v, F.FAMILY, fw, wirings=ws_of[v])
            rec['coresponse_matched'] = coresponse_classes(co, v, F.FAMILY, fw, value='matched_error',
                                                           flies='matched_flies_max_error', wirings=ws_of[v])
            rec['coresponse_near_ties'] = coresponse_near_ties(rec['coresponse'], rec['coresponse_matched'])
            mv = rec['coresponse'].get('megamat/kc_soma') or {}
            mm = rec['coresponse_matched'].get('megamat/kc_soma') or {}
            rec['moves_toward'] = bool(mv.get('moves_toward')) if mv else None
            rec['moves_toward_matched'] = bool(mm.get('moves_toward')) if mm else None
            rec['near_tie_coresponse'] = bool(rec['coresponse_near_ties'].get('megamat/kc_soma'))
            moved_stage = bool(on_t['megamat'].get('complete') and abs(on_t['megamat']['change']) > spreads['stage'])
            moved_co = any(x.get('moved_beyond_spread_T') for x in rec['coresponse'].values())
            moved_co_m = any(x.get('moved_beyond_spread_T') for x in rec['coresponse_matched'].values())
            rec.update(moved_stage_on_T=moved_stage, moved_coresponse_on_T=moved_co,
                       moved_coresponse_on_T_matched=moved_co_m)
            if len(ws_of[v]) < len(F.WIRINGS) and rec['held']:
                if moved_stage or moved_co:
                    s_arms.append(v)
                elif moved_co_m:
                    s_matched_only.append(v)
            arm_gate = rec.get('all_eight') or on_t
            gate_all = (rec.get('beside_all_flies_spreads') or {}).get('record') or rec['on_T_all_flies_spreads']
            for key, cc, gg in (('free_on_the_gate', rec['coresponse'], arm_gate),
                                ('free_on_the_gate_matched', rec['coresponse_matched'], arm_gate),
                                ('free_on_the_gate_all_flies_spreads', rec['coresponse'], gate_all)):
                ok, why = free_on_the_gate(cc, gg, failed)
                rec[key], rec[f'{key}_failed_on'] = bool(ok), why
            rec['realism'] = realism_rows(reads, v)
            rec['apl_effect'] = {w: {k: x for k, x in d.items() if k.endswith(('_pattern', '_loss')) or k == 'mean_effect'}
                                 for w, d in parts.get(v, {}).items()}
            classes[v] = rec
        # the letter over the gain arms (point 1, edit 4), of record, at matched rates, under the all-flies spreads
        idents = {pth.stem.split('_', 1)[1]: _read_json(pth) for pth in out_dir().glob('identity_*.json')}
        identity_failed = any(r.get('exact') is not True or r.get('lock_sha256') != require_lock()['sha256']
                              for r in idents.values())
        dl_rec = _read_json(out_dir() / 'dl_choice.json')
        dl_not_read = bool(dl_rec) and dl_rec.get('arm') is None and bool(dl_rec.get('why'))
        waits = []
        if co_status != 'read':
            waits.append(f'the co-response is not read ({co_status})')
        missing = [a for a in GAIN_ARMS if a not in names and not (a == 'DL' and dl_not_read)]
        if missing:
            waits.append(f'gain arms not read on every T wiring: {missing}')
        if s_arms:
            waits.append(f'arms wait on part S: {s_arms}')
        letters = {k: gain_letter(classes, identity_failed, waits, k) for k in LETTER_KEYS}
        letter = dict(letters['record'], letter_matched=letters['matched']['letter'],
                      letter_all_flies_spreads=letters['all_flies_spreads']['letter'],
                      letter_near_tie=bool(len({x['letter'] for x in letters.values()}) > 1),
                      readings=letters, rule_2=("E160 read the co-response not usable by rule 2 (its (e)): named beside "
                                                "every letter; no choice rests on the co-response"))
        controls = {a: dict(cls=classes[a].get('cls'), free_on_the_gate=classes[a].get('free_on_the_gate'),
                            moves_toward=classes[a].get('moves_toward'), held=classes[a].get('held'),
                            would_carry=('a' if classes[a].get('cls') == 'holds' else
                                         'b' if classes[a].get('free_on_the_gate') else None))
                    for a in CONTROL_ARMS if a in classes}
        beside = dict(controls=controls)
        if 'on_T' in classes.get('K0', {}):
            k = classes['K0']
            beside['k0_does_nothing_off_its_panel'] = k0_off_its_panel(
                F, k.get('all_eight') or k['on_T'], spreads, pat, pat_spreads, k.get('coresponse', {}))
        if all('on_T' in classes.get(a, {}) for a in ('B1', 'B2')):
            beside['b1_against_b2'] = {a: dict(megamat_stage_change_T=classes[a]['on_T']['megamat'].get('change'),
                                               validation2_change_T=classes[a]['on_T']['panels'].get(
                                                   'validation2/validation2/on', {}).get('change'))
                                       for a in ('B1', 'B2')}
        pd.DataFrame(mrows).to_csv(out_dir() / 'score_megamat.csv', index=False)
        panels.to_csv(out_dir() / 'score_panels.csv', index=False)
        g_panels.to_csv(out_dir() / 'score_panels_all_views.csv', index=False)
        apl.to_csv(out_dir() / 'score_apl16.csv', index=False)
        pd.DataFrame(eff_rows).to_csv(out_dir() / 'score_apl_effect.csv', index=False)
        aa.to_csv(out_dir() / 'score_aa.csv', index=False)
        co.to_csv(out_dir() / 'score_coresponse.csv', index=False)
        pat.to_csv(out_dir() / 'score_pattern_of_sharing.csv', index=False)
        kp.to_csv(out_dir() / 'score_kp_changed.csv', index=False)
        # the APL-off rows of the arms with no threshold factor whose check holds: the family's by construction
        fam_off = [a for a in names if (classes.get(a) or {}).get('apl_off_is_family') is True]
        for tab in (panels, g_panels):
            if len(tab) and 'condition' in tab.columns:
                tab['apl_off_family_by_construction'] = tab['arm'].isin(fam_off) & (tab['condition'] == 'off')
        provisional = co_status != 'read'
        out = dict(stages=list(stages), measure=F.MEASURE, stage_classes=cl, arms=names, reference=F.FAMILY,
                   letter=letter, gain_arms=list(GAIN_ARMS), control_arms=list(CONTROL_ARMS),
                   identities={w: r.get('exact') for w, r in idents.items()}, dl_choice=dl_rec or None,
                   rulings_sha256=rul['sha256'],
                   spreads=spreads, spreads_all_views=g_spreads, spreads_bar_check_e139=bar_check,
                   spreads_all_flies=spreads_all, spreads_all_flies_all_views=g_spreads_all,
                   pattern_of_sharing_spreads=pat_spreads, coresponse_status=co_status, aa_flies=AA_FLIES,
                   hold_form=HOLD_FORM, lock_sha256=require_lock()['sha256'], s_arms=s_arms,
                   s_arms_provisional=provisional, kp_changed=json.loads(kp.to_json(orient='records')),
                   beside=beside, classes=classes, time=_now(), host=_host())
        _write_json(out_dir() / 'classes.json', out)
        _write_json(out_dir() / 's_arms.json', dict(arms=s_arms, provisional=provisional,
                                                    moved_at_matched_rates_only=s_matched_only,
                                                    rule=("the megamat stage error's or the co-response's (|error|) "
                                                          "mean change over T beyond the family's spread over its "
                                                          "eight wirings; not an arm whose holds fail on two or more "
                                                          "T wirings; final only once the co-response is read"),
                                                    coresponse_status=co_status, time=_now(), host=_host()))
        _write_json(out_dir() / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock=require_lock()['sha256'], rulings=rul['sha256'],
            stage_lock=R.require_lock().get('sha256'),
            gate_measure=gate['gate'].get('measure'), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
            arms=names, **_commits()))
    return dict(letter=letter['letter'], why=letter['why'], classes={v: c.get('cls') for v, c in classes.items()})


# ---------------------------------------------------------------------------
# the model-output archive's params.csv (no simulation; written after the final score, 2026-12-04)

# the reads' columns a variants.csv row takes from the tag's row of `reads_table` (the run's own record where the row
# lacks one): both conditions' absolute parameters, the hold, the targets, the response rates and largest counts, the
# per-KC factors' summary and the hashes of the breadth and the input
VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'hold_form', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'target_on', 'target_off', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off',
    'kc_thr_factor_min', 'kc_thr_factor_max', 'thr_max_over_min', 'wAPLKC_kc_cv', 'wKCAPL_kc_cv', 'breadth_sha256',
    'input_sha256')
# the model's keyword arguments a row takes from its lane's provenance (the point's info['kws'] in
# provenance_read_<host>_<lane>.json): the family's builder, the same for every read
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response', 'one_row_per_claw',
                                'pn_claw_to_apl', 'prat_boutons', 'prat_claws', 'use_connectome_APL_weights')


def _provenance_kws() -> Dict[str, dict]:
    """Per read tag, the model's keyword arguments and the wiring's fit its lane recorded (every
    provenance_read_<host>_<lane>.json's points)."""
    out = {}
    for p in sorted(out_dir().glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'))
    return out


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E139's and E158's `write_variants`):
    one row per read the archive holds (`arch`, default archive_dir(); read/<tag>_run.json, written there by `read`
    from every host and lane that ran it). A row has the tag (the files' variant name), the arm, its role ('gain' or
    'control'), part, panel and wiring, the arm's definition (`ArmSpec`: the breadth behind its APL->KC weights as
    breadth_def, the two exponents, the threshold factor's form and power, DL's power resolved from dl_choice.json, and
    whether the drive leaves the read panel's odors out), the number of stimuli kept by a leave-out arm, the pre-pass
    of an arm whose breadth is taken again under its threshold factor (its threshold factor and fixed threshold), the
    family's saved run the read started from, a description (kind), VARIANT_READ_COLUMNS from the tag's row of
    `reads_table` (the run's own record where the row lacks one), the model's keyword arguments and the wiring's fit
    from the lane's provenance (VARIANT_KWS, fit_folder, fit_tag), and where and when it ran. Every KC's factors are in
    the archive beside the run (<tag>_factors.parquet). Written to `out` (default variants.csv in out_dir()). A run with
    no row in the reads, or a tag twice, is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    kws = _provenance_kws()
    dl = _read_json(out_dir() / 'dl_choice.json')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]

        def get(c, default=None):
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                v = d.get(c, default)
            return v

        arm = str(get('arm'))
        spec = dict(d.get('spec') or asdict(ARMS[arm]))
        power = spec.get('thr_power')
        if power == 'dl':
            power = float(ARMS[dl['arm']].thr_power) if dl.get('arm') else None
        pre = d.get('prepass') or {}
        keep = d.get('keep')
        r = dict(tag=tag, variant=tag, arm=arm, role='control' if arm in CONTROL_ARMS else 'gain',
                 part=spec.get('part'), panel=get('panel'), wiring=get('wiring'), reading=d.get('reading', 'read'),
                 model=d.get('model'), subdir='read', breadth_def=spec.get('breadth'), apl_exp=spec.get('apl_exp'),
                 kcapl_exp=spec.get('kcapl_exp'), thr_form=spec.get('thr_form'), thr_power=power,
                 drive_leave_out=spec.get('drive_leave_out'), n_stimuli_kept=None if keep is None else len(keep),
                 prepass_thr_factor=pre.get('thr_factor'), prepass_fixed_thr=pre.get('fixed_thr'),
                 start_run=d.get('start_run'))
        r['kind'] = (f"{arm} ({spec.get('description')}; {r['role']}) on the {r['panel']} input, wiring {r['wiring']}, "
                     f"at fixed scales from the family's saved run {r['start_run']}, both response rates held again at "
                     "its own counts (E139's hold)")
        for c in VARIANT_READ_COLUMNS:
            v = get(c)
            if v is None and c in VARIANT_PARAM_KEYS:
                v = (d.get('params') or {}).get(c)
            elif v is None and c.startswith('off_'):
                v = (d.get('params_off') or {}).get(c[len('off_'):])
            elif v is None and c in ('thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl', 'target_on',
                                     'target_off'):
                v = (d.get('hold') or {}).get(c)
            r[c] = v
        k = kws.get(tag) or {}
        r.update({c: (k.get('kws') or {}).get(c) for c in VARIANT_KWS})
        r.update(fit_folder=k.get('fit_folder'), fit_tag=k.get('fit_tag'), host=get('host'), lane=get('lane'),
                 time=get('time'), lock_sha256=get('lock_sha256'), queue_commit=get('queue_commit'),
                 pyolfsysm_commit=get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])[:5]}')
    df.to_csv(Path(out) if out is not None else out_dir() / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'rulings', 'identity', 'read', 'dl', 'score', 'variants'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--arms', nargs='+', help="--part read: arms, a part's name (B, T, H) for its arms, or S for "
                                              "s_arms.json's (the arms part S reads on the S wirings)")
    ap.add_argument('--wirings', default='T', choices=('T', 'S', 'all'))
    ap.add_argument('--wiring', default='real', help='--part identity: the wiring')
    ap.add_argument('--panels', nargs='+', default=list(PANELS), choices=PANELS,
                    help='--part identity: the panels')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f"E161 lock: {LOCK_PATH} ({rec['n_stimuli']} stimuli on hand, sha256 {rec['sha256'][:12]}); commit it",
              flush=True)
    elif a.part == 'rulings':
        rec = write_rulings()
        print(f"E161 rulings: {SCORE_RULINGS_COPY} and {out_dir() / SCORE_RULINGS_NAME} (notes {rec['notes_sha256']}); "
              'commit it', flush=True)
    elif a.part == 'identity':
        print(json.dumps(part_identity(a.wiring, a.panels), indent=1, default=_json_default), flush=True)
    elif a.part == 'read':
        if not a.arms:
            raise SystemExit('--part read needs --arms')
        arms = [x for name in a.arms for x in (PART_ARMS[name] if name in PART_ARMS else
                                                (_read_json(out_dir() / 's_arms.json').get('arms') or [])
                                                if name == 'S' else (name,))]
        with _family_module() as F:
            F.require_gate()
        part_read(a.lane, arms, wirings_of(a.wirings), a.reverse, a.reclaim)
    elif a.part == 'dl':
        print(json.dumps(choose_dl(), indent=1, default=_json_default), flush=True)
    elif a.part == 'score':
        print(json.dumps(part_score(a.arms), indent=1, default=_json_default), flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()

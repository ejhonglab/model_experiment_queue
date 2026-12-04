#!/usr/bin/env python3
"""E163, whether a filter at the claw removes the model's co-responders at an acceptable cost on strength by odor: the
per-claw threshold, the claw coincidence rule and two glomerulus gains given by the connectome and the ORN recordings,
at the family's antennal lobe and at the weaker normalization (experiment_priorities.md, E163; planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37). Fixed scales with both response rates held again; no
fit, no search, no gate adopted, no setting chosen.

"The family", the classes as scored, the bar and the wirings S = real, P1, P2, M1 and T = P3, P4, M2, M3 as in E136 and
E139; the readings as in E134; both response rates held again as E139's settings were (E161's hold, E139's form); the
co-response as E160's lock fixes it (E160's `run_coresponse`), and "the claws behind a response" as E160's part W reads
them (`single_claw_share`).

The bases (BASES; `base_start`):
- 'fam', the unrefitted family: each wiring at its saved runs (megamat E134's megamat_held, validation2 E136's family
  read, the mixtures E134's mixtures_held, APL16 the wiring's fit, E90's part B), the breadth behind APL->KC the lab
  input's (E161's `start_point`);
- 'inhadd314', the family's calyx at the additive term 314 of the antennal lobe's normalization (E139's saved setting
  F_inhadd314, megamat only as scored): megamat, validation2 and the mixtures E139's reads (E136's A1 model at E139's
  `point_z('F', 314)`, the lab input's breadth); APL16 E102's part-B point at 314 (E139 scores F's APL16 rows from it),
  whose breadth E102 took again at the rung (`E102.point_breadth`), so an arm at this base reads the APL16 panel on
  E102's model.

The arms (ARMS; each an existing olfsysm / pyolfsysm option, named in the lock):
- C1, C2: the per-claw threshold, `fit_mb_model`'s `claw_thr` (olfsysm mp.kc.claw_thr: each claw's drive enters the KC's
  sum as max(x - claw_thr, 0)), 40 and 70 Hz at 'fam'; at 'inhadd314' the Hz at the same quantiles of the claws' drive
  over megamat's odors with APL off (`claw_drive_quantiles`, written into the lock);
- N2: the claw coincidence rule, `n_claws_active_to_spike=2` (E13's). NOT an existing option at either base: olfsysm
  refuses it beside the family's KC-KC inhibition, and pyolfsysm's fixed-parameter simulator refuses it outright
  (`N2_REFUSALS`); its reads refuse until a ruling (the lock's open points);
- G1 (part G): each claw weighted by its PN->KC synapse count over the mean (`connectome_wPNKC`'s
  claw_weight='synapses', Pratyush's hemibrain, E27's anatomical arm), as the `_wPNKC` override;
- G2a, G2b (part G): each glomerulus's PN->claw weights times (the typical peak over its own peak) to the powers 0.5 and
  1 (E20's form, `gained_wPNKC`), the peaks the largest ORN input over the odors on hand (E161's 55 stimuli), as the
  `_wPNKC` override;
- B (part I): the base itself through the arms' path; C0, G0 (part I): a threshold of 0 Hz and G2's form at power 0,
  which must return the base.

A read is one arm at one base on one wiring and one panel's input (`read`; E161's): the arm built from the base's saved
run on the panel (`base_start`), both response counts held again at that run's own counts (E161's `hold_arm`), both
conditions run with every stage saved (E134's `run_stages`); the APL16 read also runs the arm at its held parameters on
E98's extended input (`run_extended`, the KCs at a low concentration by E102's reading); a threshold arm's megamat read
also saves its claws after the threshold ('<tag>_clawafter', E136's A3). "A read" of the entry (one arm, one base, one
wiring) is the four panels.

Parts (CLI `--part`):
- lock: experiments/E163_lock.json and results/.../lock.json, byte-identical (commit it before any read);
- rulings: experiments/E163_rulings.json and results/.../rulings.json, byte-identical, the rulings of 2026-12-03 15:52
  (notes/E163_rulings.md and its edits; commit it before the first score; the lock stands byte for byte);
- identity (part I): on one wiring, B at both bases on every panel against the saved runs, and C0 and G0 on megamat and
  APL16 against the base (0 differing counts and responses, both holds at factor 1); results/.../identity_<wiring>.json;
- read (parts C, G, S): `--arms ... --bases ... --wirings T|S|all|<label>[,<label>] [--reverse]` (G1's hemibrain reads
  beside: `--arms G1 --wirings real`); a wiring's reads wait for its exact identity at the base (`identity_waits`),
  part G's reads of a base until part C's reads of that base on T are done, and refuse once
  results/.../part_g_dropped.json exists; N2 is not read (the rulings' point 1);
- score: the classes as scored in E139 of each arm against its own base, the co-response, the single-claw share, the
  KCs at a low concentration, the bands and the APL-effect statistics, as ruled at 15:52 (`part_score`: the rulings'
  record required, the all-flies spreads and the claws after the threshold beside, failed holds, the co-response at
  matched response rates, the near-ties, the letter over C1 and C2, G1's hemibrain reads beside with no class);
- variants (no simulation): variants.csv, one row per run the model-output archive holds with its parameters, for the
  archive's params.csv (`write_variants`; archive_tools/archive_model_outputs.py takes it, the runs written in place).

Outputs: results/E163_claw_forms/ (lock.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/,
identity_<wiring>.json, score_*.csv, classes.json, variants.csv); runs in outputs/E163_claw_forms/read/ and
data/model_outputs/E163_claw_forms/read/ (E134's step-3 layout; '<tag>_extended_<on|acute_off>_<responses|
spike_counts>.parquet' beside the APL16 reads, '<tag>_clawafter' beside the threshold arms' megamat reads, and
'<tag>_factors.parquet', each KC's type, claws and threshold after the hold).

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change; no free input factor (G1's counts
and G2's one exponent); nothing published.

Usage (from the repository root):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E163_claw_forms --part read --lane <host> --arms C --bases fam inhadd314 --wirings T [--reverse]
    ./venv/bin/python -u -m experiments.E163_claw_forms --part identity --wiring real
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import resource
import socket
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E163_claw_forms'
SCRIPT = 'experiments/E163_claw_forms.py'
LOCK_COPY = H.HERE / 'experiments' / 'E163_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
ENTRY = ("experiment_priorities.md item E163 (proposed by viki 2026-12-03 12:05; moved by viki on Tom's request of "
         "2026-12-03 about 11:33, relayed by hal at 11:35)")
# the panels a read covers (E136's READ_PANELS)
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the weaker normalization's additive term (E139's rung) and E139's variant there
RUNG = 314.0
E139_VARIANT = 'F_inhadd314'
# the family's per-claw levels (Hz) of C1 and C2
FAMILY_LEVELS: Dict[str, float] = {'C1': 40.0, 'C2': 70.0}
# the coincidence rule's claws (E13's n_claws_active_to_spike)
N_CLAWS = 2
# G2's powers
G2_POWERS: Dict[str, float] = {'G2a': 0.5, 'G2b': 1.0}
# the low concentration (E102's outcome (e)): the stimulus of E98's extended input and the flies' response rate there
# (control flies, APL on; E102's `flies_low`, quoted by the entry)
FLIES_LOW_ON = 0.050
# the classes (the entry's): "through the single claws" lowers the single-claw share by this share of the base's or more
SINGLE_CLAW_FALL = 0.25
# a claw "carries" a response when it alone has half of the response's drive or more (E160's `_claws_for_half` == 1)
SINGLE_CLAW_CLAWS = 1
# the reading the single-claw share and the co-response's "moves toward the flies" are read at (megamat's somata)
SINGLE_CLAW_READING = 'megamat/kc_soma'
# Tom's objection to part G drops it whole: this file in out_dir() stops every G read
PART_G_DROPPED = 'part_g_dropped.json'
# why N2 is not an existing option at the family's bases (pyolfsysm's own refusals)
N2_REFUSALS: Tuple[str, ...] = (
    "pyolfsysm.mb_model.fit_mb_model: 'kc_kc_inh not supported with n_claws_active_to_spike (inhibition acts on somatic "
    "Vm, which then does not determine spiking)'; the family's KC-KC inhibition (wKCKC_scale > 0) is a model kwarg",
    "pyolfsysm.mb_model._simulator_unsupported_kws holds 'n_claws_active_to_spike': make_fixed_param_kc_simulator, the "
    "path of every hold and read of E136, E139, E161 and here, refuses it",
    "fit_mb_model also refuses claw_thr / claw_sat / claw_pow and ext_inh_kc beside it (the rule replaces the summed "
    "drive by a count of claws above a per-claw threshold)",
)


class NotAnOption(RuntimeError):
    """An arm that is not an existing olfsysm / pyolfsysm option at the family's bases (N2): it waits on a ruling."""


@dataclass(frozen=True)
class BaseSpec:
    """One of the two bases.

    Attributes:
        name: 'fam' or 'inhadd314'.
        description: in plain words.
        reference: the name E136's score functions read the base's saved runs under (E136's FAMILY, or E139's
            variant).
    """
    name: str
    description: str
    reference: str


BASES: Dict[str, BaseSpec] = {b.name: b for b in (
    BaseSpec('fam', 'the unrefitted family (C2 on E72 part B\'s eight wirings, each at its own fit; E83)', 'family'),
    BaseSpec('inhadd314', "the family's calyx at the additive term 314 of the antennal lobe's normalization (E139's "
             "saved setting F_inhadd314; its APL16 runs E102's part-B point at 314)", E139_VARIANT),
)}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name.
        part: 'I' (the identities), 'C' (the claw arms) or 'G' (the glomerulus gains).
        form: 'base', 'claw_thr', 'coincidence', 'synapses' or 'drive_norm'.
        level: the per-claw threshold (Hz) at 'fam' ('claw_thr'; at 'inhadd314' the quantile rule's, `claw_level`).
        power: G2's power ('drive_norm').
        description: in plain words.
    """
    name: str
    part: str
    form: str
    level: Optional[float] = None
    power: Optional[float] = None
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('B', 'I', 'base', description="the base itself through the arms' path"),
    ArmSpec('C0', 'I', 'claw_thr', level=0.0, description='a per-claw threshold of 0 Hz (returns the base)'),
    ArmSpec('G0', 'I', 'drive_norm', power=0.0, description="G2's form at power 0 (returns the base)"),
    ArmSpec('C1', 'C', 'claw_thr', level=FAMILY_LEVELS['C1'],
            description="each claw's drive enters the KC's sum as its excess over 40 Hz at the family's base (at the "
                        "weaker normalization the Hz at the same quantile of the claws' drive)"),
    ArmSpec('C2', 'C', 'claw_thr', level=FAMILY_LEVELS['C2'],
            description="each claw's drive enters the KC's sum as its excess over 70 Hz at the family's base (at the "
                        "weaker normalization the Hz at the same quantile of the claws' drive)"),
    ArmSpec('N2', 'C', 'coincidence',
            description="a KC spikes only if two of its claws are each driven above the rule's per-claw level (E13); "
                        "not an existing option beside the family's KC-KC inhibition (N2_REFUSALS)"),
    ArmSpec('G1', 'G', 'synapses',
            description="each claw weighted by its PN->KC synapse count over the mean (Pratyush's hemibrain)"),
    ArmSpec('G2a', 'G', 'drive_norm', power=G2_POWERS['G2a'],
            description="each glomerulus's PN->claw weights times (typical peak / its peak) ** 0.5"),
    ArmSpec('G2b', 'G', 'drive_norm', power=G2_POWERS['G2b'],
            description="each glomerulus's PN->claw weights times (typical peak / its peak) ** 1"),
)}
# the families of parts (a lane's --arms may name a part)
PART_ARMS: Dict[str, Tuple[str, ...]] = {'I': ('B', 'C0', 'G0'), 'C': ('C1', 'C2', 'N2'), 'G': ('G1', 'G2a', 'G2b')}


# ---------------------------------------------------------------------------
# folders and records

def out_dir() -> Path:
    """<shared>/results/E163_claw_forms/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E163_claw_forms/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E163_claw_forms/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    """The shared copy of the lock, results/.../lock.json."""
    return out_dir() / LOCK_NAME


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
    y = df.copy()
    y.columns = [str(c) for c in y.columns]
    y.to_parquet(tmp)
    os.replace(tmp, path)


def _sha(x) -> str:
    """sha256 of float64 values (E77's breadth_sha256)."""
    a = np.ascontiguousarray(np.asarray(x, dtype=float), dtype='<f8')
    return hashlib.sha256(a.tobytes()).hexdigest()


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _peak_rss_gb() -> float:
    """The process's peak resident memory so far (GB; Linux ru_maxrss in KB)."""
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def _family_module():
    """E136's module with its measure set to E139's (strength by odor alone; restored by the caller's context)."""
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


# ---------------------------------------------------------------------------
# pure pieces (no simulation; the tests plant values)

def variant_name(arm: str, base: str) -> str:
    """'<arm>_<base>', the name an arm at a base is scored under (e.g. 'C1_fam')."""
    if arm not in ARMS or base not in BASES:
        raise ValueError(f'{arm=} {base=}')
    return f'{arm}_{base}'


def parse_variant(name: str) -> Tuple[str, str]:
    """(arm, base) of a variant name (`variant_name`)."""
    arm, sep, base = str(name).partition('_')
    if not sep or arm not in ARMS or base not in BASES:
        raise ValueError(f'{name!r} is not an E163 variant')
    return arm, base


def read_tag(arm: str, base: str, panel: str, wiring: str) -> str:
    """'<arm>_<base>_<panel>_<wiring>', e.g. 'C1_fam_megamat_P3'."""
    if panel not in PANELS:
        raise ValueError(f'{panel=}')
    return f'{variant_name(arm, base)}_{panel}_{wiring}'


def quantile_levels(fam_drive: np.ndarray, weak_drive: np.ndarray, levels: Mapping[str, float]) -> Dict[str, dict]:
    """The quantile rule on pooled drives: for each named level (Hz) of the family's base, the share q of the family's
    claws' drive at or below it, and the weaker normalization's drive at that share (numpy's default, linear,
    quantile): {name: dict(level_fam, share, level_weak)}. A level of 0 stays 0."""
    f = np.asarray(fam_drive, dtype=float).ravel()
    w = np.asarray(weak_drive, dtype=float).ravel()
    if not (np.isfinite(f).all() and np.isfinite(w).all()) or not len(f) or not len(w):
        raise ValueError('the drives must be finite and not empty')
    out = {}
    for k, v in levels.items():
        v = float(v)
        q = float(np.mean(f <= v))
        out[k] = dict(level_fam=v, share=q, level_weak=0.0 if v == 0.0 else float(np.quantile(w, q)))
    return out


def typical_peak(peaks: pd.Series) -> float:
    """The typical peak of G2: the geometric mean of the glomeruli's peaks (all positive), which G2's gain keeps at
    every power (`drive_norm_gains_of`). ValueError where a peak is not positive."""
    p = peaks.astype(float)
    if not (p > 0).all():
        raise ValueError(f'{int((p <= 0).sum())} glomeruli with a peak <= 0')
    return float(np.exp(np.log(p.to_numpy()).mean()))


def drive_norm_gains_of(peaks: pd.Series, power: float) -> pd.Series:
    """G2's gain per glomerulus: (typical peak / its peak) ** power (E20's form; `typical_peak`); exactly 1 for every
    glomerulus at power 0."""
    p = peaks.astype(float)
    if float(power) == 0.0:
        return pd.Series(1.0, index=p.index)
    return (typical_peak(p) / p) ** float(power)


def scale_columns(W: pd.DataFrame, gains: pd.Series, level: str = 'glomerulus') -> pd.DataFrame:
    """A claw x bouton matrix with each column times its glomerulus's gain (`gains` by glomerulus; a glomerulus
    without a gain keeps 1, E20's rule for the glomeruli without ORN input)."""
    g = gains.reindex(W.columns.get_level_values(level)).fillna(1.0).to_numpy(dtype=float)
    return pd.DataFrame(W.to_numpy(dtype=float) * g[None, :], index=W.index, columns=W.columns)


def scale_rows(W: pd.DataFrame, weights: pd.Series) -> pd.DataFrame:
    """A claw x bouton matrix with each claw's row times its weight (`weights` indexed like W's rows)."""
    if not weights.index.equals(W.index):
        raise ValueError("the claw weights' index is not the wiring's rows")
    w = weights.to_numpy(dtype=float)
    return pd.DataFrame(W.to_numpy(dtype=float) * w[:, None], index=W.index, columns=W.columns)


def claws_for_half(d: np.ndarray) -> float:
    """E160's `_claws_for_half`: the fewest claws (by drive) whose positive drive sums to half the KC's summed positive
    drive; NaN without positive drive."""
    from experiments import E160_coresponders as E160
    return E160._claws_for_half(d)


def single_claw_counts(D: np.ndarray, kc_of_claw: np.ndarray, kc_ids: np.ndarray, responds: np.ndarray) -> dict:
    """The single-claw share's counts: of the responses (`responds`: KCs x odors, KCs in `kc_ids` order), those whose
    drive (`D`: claws x odors, positive part taken here; claws of KC `kc_of_claw`) is carried by one claw by half or more
    (`claws_for_half` == SINGLE_CLAW_CLAWS); a response with no positive drive counts as not carried by one claw.
    Returns dict(n_responses, n_single, share)."""
    D = np.clip(np.asarray(D, dtype=float), 0.0, None)
    R_ = np.asarray(responds, dtype=float) > 0.5
    kc_of = np.asarray(kc_of_claw)
    rows = pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).to_dict()
    n, k = 0, 0
    for i, kc in enumerate(np.asarray(kc_ids)):
        js = np.flatnonzero(R_[i])
        if not len(js):
            continue
        idx = rows.get(kc, [])
        for j in js:
            n += 1
            if idx and claws_for_half(D[idx, j]) == SINGLE_CLAW_CLAWS:
                k += 1
    return dict(n_responses=int(n), n_single=int(k), share=float(k / n) if n else float('nan'))


def through_single_claws(moves_toward: bool, arm_share: float, base_share: float,
                         fall: float = SINGLE_CLAW_FALL) -> bool:
    """"Through the single claws": an arm that moves the co-response toward the flies also lowers the single-claw share
    by `fall` (a quarter) of its base's or more (both the means over the arm's wirings)."""
    return bool(moves_toward and np.isfinite(arm_share) and np.isfinite(base_share) and base_share > 0
                and arm_share <= (1.0 - fall) * base_share)


def same_at_both_bases(cls: Mapping[str, Optional[str]], moves: Mapping[str, Optional[bool]]) -> Optional[bool]:
    """"The same at both bases": an arm's class on the gate (`cls`, per base) and whether it moves the co-response
    toward the flies (`moves`, per base) do not differ between the two bases; None unless both are known at both."""
    if any(cls.get(b) is None or moves.get(b) is None for b in BASES):
        return None
    return bool(len({cls[b] for b in BASES}) == 1 and len({bool(moves[b]) for b in BASES}) == 1)


def outcome_letter(identity_failed: bool, arms: Mapping[str, Mapping]) -> str:
    """The entry's outcome over the claw arms, the first of (z), (a), (b), (c), (d) that applies: (z) an identity
    fails; (a) an arm holds (E136's class 'holds' at either base); (b) none holds and one is free on the gate; (c) arms
    move the co-response toward the flies only at a cost on the gate; (d) no arm moves the co-response. `arms`: per
    (arm, base) name, its 'cls', 'free_on_the_gate' and 'moves_toward' (at megamat's somata)."""
    if identity_failed:
        return 'z'
    if any(r.get('cls') == 'holds' for r in arms.values()):
        return 'a'
    if any(r.get('free_on_the_gate') for r in arms.values()):
        return 'b'
    if any(r.get('moves_toward') for r in arms.values()):
        return 'c'
    return 'd'


# ---------------------------------------------------------------------------
# the bases, the levels and the gains

def _e139():
    from experiments import E139_normalization_ladder as E139
    return E139


def base_start(base: str, wiring: str, panel: str) -> dict:
    """A read's start at a base: the base's saved run on the panel and wiring and its APL-on parameters (E161's
    `start_point` at 'fam'; at 'inhadd314' E139's read F_inhadd314 on megamat, validation2 and the mixtures, and E102's
    point at 314 on the APL16 input), the model kwargs beside the family's (the run's own pn_inhadd and pn_inhsc at
    'inhadd314') and the breadth behind the APL->KC weights (None: the lab input's; E102's at the rung on 'inhadd314's
    APL16 input, checked against the point's breadth_sha256). Returns dict(params, run, kws, breadth, breadth_source)."""
    from experiments import E161_kc_specific_gains as E161
    if base not in BASES or panel not in PANELS:
        raise ValueError(f'{base=} {panel=}')
    if base == 'fam':
        p, run = E161.start_point(wiring, panel)
        return dict(params=p, run=run, kws={}, breadth=None, breadth_source="the lab input's (E83 wiring_parts)")
    E139 = _e139()
    if panel == 'apl16':
        from experiments import E102_antennal_lobe_normalization as E102
        run = E139.load_e102_run(RUNG, wiring)
        if run is None:
            raise FileNotFoundError(f"E102's point at {RUNG:g} on {wiring} is not saved")
        info = run.info
        kws = dict(pn_inhadd=float(info['pn_inhadd']), pn_inhsc=float(info['pn_inhsc']))
        breadth = E102.point_breadth(wiring, kws)
        if _sha(breadth.to_numpy()) != info.get('breadth_sha256'):
            raise RuntimeError(f"{wiring}: E102's breadth at {RUNG:g} taken again differs from its point's")
        return dict(params={k: float(v) for k, v in info['params'].items()}, run=run, kws=kws, breadth=breadth,
                    breadth_source=f"E102's at {RUNG:g} (E102.point_breadth; its point's breadth_sha256)")
    with _family_module() as F:
        run = E139.load_variant_run(F.ReadPoint(E139_VARIANT, panel, wiring, None))
    if run is None:
        raise FileNotFoundError(f"E139's {E139_VARIANT} {panel} run on {wiring} is not saved")
    info = run.info
    kws = dict(pn_inhadd=float(info['pn_inhadd']), pn_inhsc=float(info['pn_inhsc']))
    return dict(params={k: float(v) for k, v in info['params'].items()}, run=run, kws=kws, breadth=None,
                breadth_source="the lab input's (E83 wiring_parts), as E136's read_at holds it")


def claw_drive(run, condition: str = 'off') -> np.ndarray:
    """A saved run's claws' drive: the window mean of each claw's input (E90's claw_win: the claw's PN input minus
    APL's inhibition, clipped at 0, before any per-claw transfer) on every odor of the run, with APL off by default."""
    return run.conditions[condition]['claw_win'].to_numpy(dtype=float)


def claw_drive_quantiles(wirings: Optional[Sequence[str]] = None) -> dict:
    """The quantile rule (the entry's): the claws' drive over megamat's odors with APL off at each base's saved megamat
    run (`claw_drive`), pooled over `wirings` (default all eight); the share of the family's drive at or below each of
    FAMILY_LEVELS and the weaker normalization's drive at that share (`quantile_levels`), the pooled values of record
    and each wiring's beside."""
    from experiments import E136_stage_population_fit as F
    ws = tuple(F.WIRINGS if wirings is None else wirings)
    drives = {b: {} for b in BASES}
    for w in ws:
        for b in BASES:
            drives[b][w] = claw_drive(base_start(b, w, 'megamat')['run'])
    pooled = quantile_levels(np.concatenate([drives['fam'][w].ravel() for w in ws]),
                             np.concatenate([drives['inhadd314'][w].ravel() for w in ws]), FAMILY_LEVELS)
    per = {w: quantile_levels(drives['fam'][w], drives['inhadd314'][w], FAMILY_LEVELS) for w in ws}
    desc = {b: {w: dict(n=int(d.size), mean=float(d.mean()), median=float(np.median(d)), p90=float(np.quantile(d, 0.9)),
                        max=float(d.max())) for w, d in drives[b].items()} for b in BASES}
    return dict(wirings=list(ws), pooled=pooled, per_wiring=per, drive=desc,
                levels={'fam': {k: float(v) for k, v in FAMILY_LEVELS.items()},
                        'inhadd314': {k: float(v['level_weak']) for k, v in pooled.items()}})


def claw_level(arm: str, base: str, lock: Optional[Mapping] = None) -> float:
    """A threshold arm's level (Hz) at a base: the arm's own at 'fam' (and 0 for C0 at both); at 'inhadd314' the lock's
    quantile rule (`claw_drive_quantiles`' 'levels', written into the lock)."""
    spec = ARMS[arm]
    if spec.form != 'claw_thr':
        raise ValueError(f'{arm} has no per-claw threshold')
    if base == 'fam' or float(spec.level) == 0.0:
        return float(spec.level)
    lock = lock if lock is not None else require_lock(check_git=False)
    return float(lock['quantile_rule']['levels'][base][arm])


_C: dict = {}


def synapse_claw_weights() -> pd.Series:
    """G1's claw weights: each claw's PN->KC synapse count over the mean over the hemibrain's claws, from
    `connectome_wPNKC` with the family's wiring kwargs and claw_weight='synapses' (Pratyush's hemibrain; E27's
    anatomical arm), one value per claw row (its one non-zero entry), indexed like the family's claw x bouton matrix.
    RuntimeError unless that matrix has the hemibrain wiring's rows, columns and non-zero entries exactly. Cached."""
    if 'syn' not in _C:
        from experiments import E10_joint_fit as J
        from experiments import E83_cross_wiring_fit as E83
        from pyolfsysm import mb_model as M
        W = E83.wiring_parts('real')['W']
        S = M.connectome_wPNKC(**M.get_connectome_wPNKC_params(dict(J.base_kws(None), claw_weight='synapses')))
        if not (S.index.equals(W.index) and S.columns.equals(W.columns)
                and np.array_equal(S.to_numpy() > 0, W.to_numpy() > 0)):
            raise RuntimeError("claw_weight='synapses' gives another matrix than the family's hemibrain wiring")
        if ((S.to_numpy() > 0).sum(axis=1) != 1).any():
            raise RuntimeError('a claw without exactly one synapse-weighted entry')
        _C['syn'] = pd.Series(S.to_numpy(dtype=float).sum(axis=1), index=S.index, name='claw_weight')
    return _C['syn']


def glomerulus_peaks() -> pd.Series:
    """G2's peaks: each glomerulus's largest ORN input over the odors on hand (E161's `on_hand`: the model inputs of
    megamat, validation2, the mixture sessions and the APL16 panel, 55 stimuli; Hz, as the model takes them)."""
    from experiments import E161_kc_specific_gains as E161
    X, _ = E161.on_hand()
    return X.max(axis=1).astype(float).rename('peak')


def drive_norm_gains(power: float) -> pd.Series:
    """G2's gains at a power on the glomeruli with ORN input (`drive_norm_gains_of` of `glomerulus_peaks`)."""
    return drive_norm_gains_of(glomerulus_peaks(), power)


def arm_wiring(arm: str, wiring: str) -> Optional[pd.DataFrame]:
    """An arm's claw x bouton matrix on a wiring: None (the wiring's own) for every arm but G1, G0, G2a and G2b; G1 the
    wiring's matrix with each claw's row times its synapse weight (`synapse_claw_weights`: a claw keeps its own count on
    a re-drawn wiring, whose rows are the hemibrain's claws); G0, G2a, G2b each glomerulus's columns times its gain
    (`drive_norm_gains`)."""
    from experiments import E83_cross_wiring_fit as E83
    spec = ARMS[arm]
    if spec.form not in ('synapses', 'drive_norm'):
        return None
    W = E83.wiring_parts(wiring)['W']
    if spec.form == 'synapses':
        s = synapse_claw_weights()
        if not s.index.equals(W.index):
            raise RuntimeError(f"{wiring}: the wiring's rows are not the hemibrain's claws")
        return scale_rows(W, s)
    return scale_columns(W, drive_norm_gains(float(spec.power)))


# ---------------------------------------------------------------------------
# the model of an arm, its hold and its read

def build_model(wiring: str, panel: str, params: Mapping[str, float], kws: Optional[Mapping] = None,
                breadth: Optional[pd.Series] = None, W: Optional[pd.DataFrame] = None,
                orn: Optional[pd.DataFrame] = None):
    """The family on one wiring as E134's `build_family` builds it (E83's `build_simulator`: the bouton base's kwargs,
    the wiring's normalized APL weights, APL->KC breadth-weighted at E83's BREADTH_K, the KC-KC scale and tau), with
    three overrides, each the family's when None: `kws` (model kwargs beside the family's, e.g. claw_thr, pn_inhadd),
    `breadth` (behind the APL->KC weights; the lab input's) and `W` (the claw x bouton matrix passed as `_wPNKC`).
    With none given its outputs are build_family's. Returns E134's Built."""
    from experiments import E10_joint_fit as J
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from experiments.E77_input_screen import _scalar_kws
    from kcq import stage_readings as R
    from pyolfsysm.mb_model import make_fixed_param_kc_simulator
    Pp = E83.wiring_parts(wiring)
    given = orn
    orn = B.panel_input(panel) if orn is None else orn
    p = dict(params)
    W0 = Pp['W']
    W = W0 if W is None else W
    if not (W.index.equals(W0.index) and W.columns.equals(W0.columns)):
        raise ValueError(f"{wiring}: a claw x bouton matrix with other rows or columns than the wiring's")
    b = Pp['breadth'] if breadth is None else breadth
    wnorm = Pp['wnorm']
    wAPLKC = J.breadth_weights(wnorm['wAPLKC'], b, E83.BREADTH_K)
    extra = dict(kws or {})
    sim, _ = make_fixed_param_kc_simulator(orn, initial_params=p, **dict(J.base_kws(None), **extra), _wPNKC=W,
                                           _wAPLKC=wAPLKC, _wKCAPL=wnorm['wKCAPL'], _wAPLPN=wnorm['wAPLPN'],
                                           _wPNAPL=wnorm['wPNAPL'], kc_kc_inh=p['wKCKC_scale'], kc_kc_tau=J.TAU)
    cells = dict(zip(sim.__code__.co_freevars, sim.__closure__))
    if not np.array_equal(cells['wAPLKC_unscaled'].cell_contents.ravel(), wAPLKC.to_numpy()):
        raise RuntimeError("the simulator's unscaled APL->KC weights are not the ones it was built with")
    info = dict(model=B.FAMILY, wiring=wiring, fit_folder=Pp['folder'], fit_tag=Pp['tag'],
                kws=_scalar_kws(dict(J.base_kws(None), **extra, kc_kc_inh=p['wKCKC_scale'], kc_kc_tau=J.TAU)),
                breadth='the lab input\'s (E83 wiring_parts)' if breadth is None else f'given, sha256 {_sha(b)}',
                e163_W_sha256=None if W is W0 else _sha(W.to_numpy()), **B._override_record(given, extra))
    return B._simulator_built(sim, cells, W, p, orn, R.STAGE_FILES, info)


def build_arm(arm: str, base: str, wiring: str, panel: str, params: Mapping[str, float], start: Optional[dict] = None,
              orn: Optional[pd.DataFrame] = None, lock: Optional[Mapping] = None):
    """An arm's model at a base on a wiring and a panel's input (or `orn`) at `params` (`build_model` with the base's
    kwargs and breadth, `base_start`, and the arm's option: claw_thr at `claw_level`, or the `_wPNKC` override of
    `arm_wiring`). NotAnOption for N2. Returns (Built, the arm's record: form, claw_thr, W_sha256, kws)."""
    spec = ARMS[arm]
    if spec.form == 'coincidence':
        raise NotAnOption(f'{arm} is not an existing option at the family\'s bases: ' + ' | '.join(N2_REFUSALS))
    st = start if start is not None else base_start(base, wiring, panel)
    kws = dict(st['kws'])
    ct = None
    if spec.form == 'claw_thr':
        ct = claw_level(arm, base, lock)
        kws['claw_thr'] = float(ct)
    W = arm_wiring(arm, wiring)
    built = build_model(wiring, panel, params, kws=kws, breadth=st['breadth'], W=W, orn=orn)
    rec = dict(arm=arm, base=base, form=spec.form, claw_thr=ct, power=spec.power,
               W_sha256=None if W is None else _sha(W.to_numpy()), kws={k: float(v) for k, v in kws.items()},
               breadth_source=st['breadth_source'])
    built.info.update(e163=rec)
    return built, rec


def run_extended(arm: str, base: str, wiring: str, params: Mapping[str, float], params_off: Mapping[str, float],
                 start: dict, held: Mapping[str, Tuple[pd.DataFrame, pd.DataFrame]],
                 lock: Optional[Mapping] = None) -> Tuple[Dict[str, Dict[str, pd.DataFrame]], dict]:
    """The KCs at a low concentration (E102's reading): the arm at its APL16 read's held parameters on E98's extended
    input (`E98.b1_input`: the lab's 16 odors first, then the added stimuli), APL on and acutely off; the 16 panel
    columns must equal the held APL16 run's counts and responses (E102's check). Returns ({'on', 'off'}: {'responses',
    'spike_counts'}, record: the stimulus' rates, the check)."""
    from experiments import E102_antennal_lobe_normalization as E102
    from experiments import E98_apl_response_strength as E98
    from kcq import stage_readings as R
    x, _ = E98.b1_input()
    built, _ = build_arm(arm, base, wiring, 'apl16', params, start=start, orn=x, lock=lock)
    out = {}
    for c, p in (('on', params), ('off', params_off)):
        r, s = built.sim(dict(p))
        out[c] = dict(responses=r, spike_counts=s)
    del built
    gc.collect()
    chk = {}
    for c in R.CONDITIONS:
        for k, i in (('responses', 0), ('spike_counts', 1)):
            ext = H.abbrev_columns(out[c][k].iloc[:, :16])
            hd = H.abbrev_columns(held[c][i])
            same = ext.shape == hd.shape and list(ext.columns) == list(hd.columns)
            chk[f'{c}_{k}'] = int((ext.to_numpy(dtype=float) != hd.to_numpy(dtype=float)).sum()) if same else -1
    rates = {}
    od = out['on']['responses'].columns.get_level_values('odor') if isinstance(out['on']['responses'].columns,
                                                                               pd.MultiIndex) else out['on']['responses'].columns
    j = [i for i, o in enumerate(od) if str(o) == E102.LOW_CARRYING]
    for c in R.CONDITIONS:
        rates[c] = float(out[c]['responses'].iloc[:, j[0]].astype(float).mean()) if j else float('nan')
    return out, dict(stimulus=E102.LOW_CARRYING, rate_on=rates['on'], rate_off=rates['off'], panel_columns_differ=chk,
                     matches_held=bool(all(v == 0 for v in chk.values())), n_stimuli=int(x.shape[1]))


def run_read(arm: str, base: str, wiring: str, panel: str, label: str = 'E163', lock: Optional[Mapping] = None,
             extended: bool = True, claw_after: bool = True) -> dict:
    """One read without claiming or saving: the arm at the base built from the base's saved run on the panel
    (`base_start`, `build_arm`), both rates held at that run's own response counts (E161's `family_counts` and
    `hold_arm`: E139's hold, the threshold with APL off, then one factor on APL->KC with KC->APL and bouton->APL tied),
    both conditions run with every stage saved (E134's `run_stages`, which must give the hold's outputs exactly). With
    `claw_after`, a threshold arm's megamat read also reads its claws after the threshold (E136's
    `claw_reader_after_threshold`); with `extended`, the APL16 read also runs E98's extended input (`run_extended`).
    Returns dict(out, out_clawafter, ext, ext_record, hold, params, params_off, targets, start, built, arm_record,
    thresholds, start_params, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from experiments import E161_kc_specific_gains as E161
    from kcq import stage_readings as R
    t0 = time.time()
    st = base_start(base, wiring, panel)
    p0, start = st['params'], st['run']
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, arec = build_arm(arm, base, wiring, panel, p0, start=st, lock=lock)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=f'{label} {read_tag(arm, base, panel, wiring)}')
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{arm} {base} {panel} {wiring}: {hold['on'][0].size} entries, the base's saved run {size}")
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{arm} {base} {panel} {wiring} {c}: the saved run differs from the hold's outputs")
    out2 = None
    if claw_after and arec['claw_thr'] and panel == 'megamat':
        from experiments import E136_stage_population_fit as F
        out2 = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff,
                            claw_reader=F.claw_reader_after_threshold(float(arec['claw_thr'])))
    mp, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    ext, erec = None, None
    if extended and panel == 'apl16':
        held = {c: (out[c]['responses'], out[c]['spike_counts']) for c in R.CONDITIONS}
        ext, erec = run_extended(arm, base, wiring, p, poff, st, held, lock=lock)
    return dict(arm=arm, base=base, wiring=wiring, panel=panel, out=out, out_clawafter=out2, ext=ext, ext_record=erec,
                hold=hold, params=p, params_off=poff, targets=targets, start=start, start_params=p0, built=built,
                arm_record=arec, thresholds=thr, seconds=round(time.time() - t0, 1), peak_rss_gb=_peak_rss_gb())


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def _rates_by_type(responses: pd.DataFrame) -> Dict[str, float]:
    from experiments import E161_kc_specific_gains as E161
    return E161._rates_by_type(responses)


def save_read(tag: str, rr: Mapping, lane: str, lock: Mapping, part: str = 'read') -> dict:
    """A read's runs saved in `read_dirs` (E134's step-3 layout; the claws after the threshold as '<tag>_clawafter';
    the extended input's responses and spike counts as '<tag>_extended_<on|acute_off>_<...>.parquet'; each KC's type,
    claws and threshold after the hold as '<tag>_factors.parquet'), its row in reads_<host>_<lane>.csv and its
    provenance (H.model_provenance) in provenance_read_<host>_<lane>.json. Returns the row."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    arm, base, panel, wiring = rr['arm'], rr['base'], rr['panel'], rr['wiring']
    if tag != read_tag(arm, base, panel, wiring):
        raise ValueError(f'{tag} is not the read of {arm} {base} {panel} {wiring}')
    built, hold, p, poff = rr['built'], rr['hold'], rr['params'], rr['params_off']
    info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, base=base, spec=asdict(ARMS[arm]),
                params=p, params_off=poff, start_params=rr['start_params'], start_run=rr['start'].tag,
                start_source=rr['start'].source, e163=rr['arm_record'],
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, part=part, time=_now())
    R.save_step3_run(tag, rr['out'], built.meta, built.orn, info, read_dirs())
    if rr.get('out_clawafter') is not None:
        R.save_step3_run(f'{tag}_clawafter', rr['out_clawafter'], built.meta, built.orn,
                         dict(info, tag=f'{tag}_clawafter', reading='read, claws after the threshold'), read_dirs())
    sc = rr['out']['on']['spike_counts']
    tab = pd.DataFrame(index=pd.Index(np.asarray(sc.index.get_level_values(H.KC_ID_LEVEL)), name=H.KC_ID_LEVEL))
    if H.KC_TYPE_LEVEL in sc.index.names:
        tab['kc_type'] = np.asarray(sc.index.get_level_values(H.KC_TYPE_LEVEL)).astype(str)
    nc = pd.Series(np.asarray(built.meta['kc_of_claw'])).value_counts()
    tab['n_claws'] = nc.reindex(tab.index).fillna(0).astype(int).to_numpy()
    thr = rr['thresholds']
    tab['threshold'] = thr if len(thr) == len(tab) else np.nan
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        if rr.get('ext') is not None:
            for c in R.CONDITIONS:
                for k in ('responses', 'spike_counts'):
                    _put_parquet(rr['ext'][c][k], Path(d) / f'{tag}_extended_{R.CONDITION_FILE[c]}_{k}.parquet')
    t_off, t_on, f_off, f_on = rr['targets']
    row = dict(tag=tag, arm=arm, base=base, part=ARMS[arm].part, panel=panel, wiring=wiring,
               claw_thr=rr['arm_record']['claw_thr'], power=rr['arm_record']['power'],
               W_sha256=rr['arm_record']['W_sha256'], **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = rr['out'][c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(rr['out'][c]['spike_counts'].to_numpy(dtype=float).max()),
                    **{f'rate_{c}_{t}': v for t, v in _rates_by_type(resp).items()}})
    erec = rr.get('ext_record') or {}
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               thr_mean=float(np.nanmean(thr)) if len(thr) else np.nan,
               low_rate_on=erec.get('rate_on', np.nan), low_rate_off=erec.get('rate_off', np.nan),
               low_matches_held=erec.get('matches_held'), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'],
               host=_host(), lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               input_sha256=frame_sha256(built.orn), lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(arm: str, base: str, wiring: str, panel: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read of one arm at one base on one wiring and panel, claimed by mkdir of results/.../claims/<tag>/ (E134's
    `claim`; None if done or claimed elsewhere; released on failure): `run_read`, then `save_read`. RuntimeError
    before any claim while the wiring's identity is not exact at the base (`identity_waits`; the rulings' point 16)."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, base, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    if ARMS[arm].form == 'coincidence':
        raise NotAnOption(f'{tag}: ' + ' | '.join(N2_REFUSALS))
    why = identity_waits(wiring, base, lock)
    if why:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E163 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, base, wiring, panel, lock=lock)
        row = save_read(tag, rr, lane, lock)
        print(f"E163 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g}", flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def wirings_of(which: str) -> Tuple[str, ...]:
    """'T', 'S' or 'all' as wiring labels (E136's), or one wiring's label or several comma-separated (e.g. 'real', the
    hemibrain wiring of G1's reads beside, the rulings' point 6). ValueError for an unknown label."""
    from experiments import E136_stage_population_fit as F
    groups = {'T': F.T_WIRINGS, 'S': F.S_WIRINGS, 'all': F.WIRINGS}
    if which in groups:
        return tuple(groups[which])
    ws = tuple(w for w in str(which).split(',') if w)
    bad = [w for w in ws if w not in F.WIRINGS]
    if bad or not ws:
        raise ValueError(f'unknown wirings {bad or which!r}: T, S, all or labels of {list(F.WIRINGS)}')
    return ws


def identity_waits(wiring: str, base: str, lock: Optional[Mapping] = None) -> Optional[str]:
    """Why a wiring's reads at a base must wait for part I (None if they need not; the rulings' point 16, as in E161: a
    wiring's identity before its reads): results/.../identity_<wiring>.json absent, not exact, under another lock than
    the committed one, or without the base's B checks on all four panels."""
    rec = _read_json(out_dir() / f'identity_{wiring}.json')
    if not rec:
        return f'part I is not done on {wiring} (no identity_{wiring}.json)'
    lock = lock if lock is not None else require_lock()
    if rec.get('lock_sha256') != lock['sha256']:
        return f'identity_{wiring}.json is under another lock'
    if rec.get('exact') is not True:
        return f'the identity on {wiring} is not exact (outcome (z): its reads stop)'
    rb = (rec.get('bases') or {}).get(base) or {}
    missing = [p for p in PANELS if not (rb.get(f'B/{p}') or {}).get('exact')]
    if missing:
        return f'the identity on {wiring} has no exact B check at {base} on {missing}'
    return None


def planned_reads(arms: Sequence[str], bases: Sequence[str], wirings: Sequence[str]) -> List[Tuple[str, str, str, str]]:
    """(arm, base, panel, wiring) in a forward lane's order: per base, per arm, per wiring, the four panels (one read
    of the entry)."""
    bad = [a for a in arms if a not in ARMS] + [b for b in bases if b not in BASES]
    if bad:
        raise ValueError(f'unknown arms or bases {bad}')
    return [(a, b, p, w) for b in bases for a in arms for w in wirings for p in PANELS]


def part_g_waits(base: str, done: set) -> Optional[str]:
    """Why a G read of a base must wait (None if it need not): part G dropped (PART_G_DROPPED exists), or a read of
    part C's runnable arms (C1, C2) at that base on the T wirings not done (the entry: no arm of part G is read before
    the claw arms of the same base; the rulings' edits: part C on T at that base is the condition, on any wiring the G
    read is on, the hemibrain's included)."""
    from experiments import E136_stage_population_fit as F
    if (out_dir() / PART_G_DROPPED).exists():
        return f'part G is dropped ({PART_G_DROPPED})'
    missing = [read_tag(a, base, p, w) for a in ('C1', 'C2') for w in F.T_WIRINGS for p in PANELS
               if read_tag(a, base, p, w) not in done]
    return f'part C on T at {base} is not read ({len(missing)} reads left)' if missing else None


def part_read(lane: str, arms: Sequence[str], bases: Sequence[str], wirings: Sequence[str], reverse: bool = False,
              reclaim: bool = False) -> None:
    """A lane of reads: every planned read (`planned_reads`; reversed with `reverse`) not done or claimed elsewhere; N2
    is skipped (not read in this experiment: the rulings' point 1), a wiring's reads at a base while its identity is
    not exact there (`identity_waits`), part G's reads of a base while `part_g_waits` says so."""
    lock = require_lock()
    jobs = planned_reads(arms, bases, wirings)
    for a, b, p, w in (jobs[::-1] if reverse else jobs):
        tag = read_tag(a, b, p, w)
        done = set(reads_table().tag)
        if tag in done:
            continue
        if ARMS[a].form == 'coincidence':
            print(f'E163 {tag}: skipped, N2 is not read in this experiment (the rulings\' point 1)', flush=True)
            continue
        why = identity_waits(w, b, lock)
        if why is None and ARMS[a].part == 'G':
            why = part_g_waits(b, done)
        if why:
            print(f'E163 {tag}: skipped, {why}', flush=True)
            continue
        read(a, b, w, p, lane, reclaim, done)


# ---------------------------------------------------------------------------
# the lock

# the classes, outcomes and predictions as the entry fixes them (copied, not paraphrased where it matters)
CLASSES: Dict[str, str] = {
    'on_the_gate': 'as scored in E139, each arm against its own base',
    'moves_toward_the_flies': ("as in E161: |error| of the co-response (E160's one-fly units) falls by more than the "
                               "base's spread over its wirings on six of the eight wirings (CO_MOVES_ON)"),
    'at_the_flies': "as in E161: the arm's mean |error| inside the most atypical fly's",
    'free_on_the_gate': ("as in E161: moves the co-response toward the flies at megamat's somata and validation2's "
                         "baseline somata, and no worsening of the megamat stage error, of a stage or of a held-out "
                         "panel beyond the spread"),
    'through_the_single_claws': ('an arm that moves the co-response toward the flies also lowers the single-claw share '
                                 'by a quarter or more'),
    'the_same_at_both_bases': "an arm's class on the gate and on the co-response does not differ between the two bases",
}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). The arms concerned stop.',
    'a': ("An arm holds (1 in 8). It goes to Tom and Yang as a candidate, is read as a population of model flies, and is "
          "confirmed on the co-response at validation2's sets i and j and at the control mixtures, once."),
    'b': ('No arm holds, and one is free on the gate (1 in 4). A rule at the claw filters co-responders at no cost on '
          'strength. It is the arm for the combination.'),
    'c': ('Arms move the co-response only at a cost on the gate (1 in 3). The filter works and is paid for in strength '
          "by odor, as on the earlier target. The trade is tabled beside E161's."),
    'd': ('No arm moves the co-response (1 in 4). The co-responders are not single-claw responses that a claw rule '
          'removes.'),
    'beside': "whether a class is the same at both bases; what each arm does to the KCs at a low concentration; what "
              "part G's arms do",
    'rule': ("the first of (z), (a), (b), (c), (d) that applies, over the claw arms; part G is classed the same way and "
             "reported beside, so that its dropping changes no outcome"),
}
PREDICTIONS: Dict[str, str] = {
    'z': '1 in 20', 'a': '1 in 8', 'b': '1 in 4', 'c': '1 in 3', 'd': '1 in 4',
    'megamat_stage_error': ('the claw arms are expected to raise megamat\'s soma error more often than lower it (the '
                            'reference model, a 40 Hz per-claw threshold and a glomerulus gain, reads 1.12 at megamat\'s '
                            'somata on one wiring against the family\'s 0.90); about 1 in 8 that an arm holds'),
    'coresponse': ('about 1 in 2 that the coincidence rule or the higher threshold lowers it beyond the family\'s '
                   'spread, and about 1 in 4 that one does so at no cost on the gate'),
}
# the points where the entry is silent and this code chose (for the planner before any arm is read)
OPEN_POINTS: Tuple[str, ...] = (
    "N2 (the claw coincidence rule) is not an existing option at either base (N2_REFUSALS): olfsysm refuses "
    "n_claws_active_to_spike beside the family's KC-KC inhibition, and the fixed-parameter simulator every hold uses "
    "refuses it outright. Its reads refuse until a ruling: drop N2; or N2 with the KC-KC scale at 0 (under the rule it "
    "cannot act on spiking) through a fit_mb_model call per simulation of the hold (existing options; about 20 to 40 "
    "full model calls a panel); or an olfsysm change, which waits on Yang's OK. Part C is C1 and C2 until then.",
    "The base at the weaker normalization on the APL16 panel is E102's point at 314 (its breadth taken again at the "
    "rung, E102.point_breadth), as E139 scores F_inhadd314's APL16 rows; on the other panels E139's reads (the lab "
    "input's breadth). Every arm at that base reads the APL16 panel on E102's model with the arm's change.",
    "A read starts from the base's saved run on the panel and wiring and holds both response counts at that run's own "
    "counts (E161's rule, point 1 of its rulings), so that the base through the arms' path returns its saved run.",
    "The quantile rule: the claws' drive is E90's claw_win (the window mean, 0 to 0.5 s, of each claw's PN input with "
    "APL off, spontaneous input included: the drive claw_thr acts on), over every claw and megamat's 17 odors, pooled "
    "over the eight wirings (each wiring's beside); the share is the family's drive at or below 40 and 70 Hz, the "
    "weaker normalization's level its drive at that share (numpy's linear quantile).",
    "A threshold arm's saved claw stage is the claws' input before the threshold (E90's claw_inputs, as E136's A3 reads "
    "were saved), the claws after the threshold beside at megamat ('<tag>_clawafter').",
    "G1 on the re-drawn wirings: a claw keeps its own synapse count (the shuffles keep a claw's row and change its "
    "bouton); the counts over their mean over the hemibrain's 9867 claws (claw_weight='synapses', all claws with input).",
    "G2's peaks are each glomerulus's largest ORN input (the model's input, Hz) over the 55 stimuli on hand (E161's "
    "odors on hand); the typical peak is their geometric mean over the 36 glomeruli with ORN input (kept exactly at "
    "every power; the median beside); the gain multiplies the PN->claw weights of the glomerulus's boutons (E20's form, "
    "spontaneous drive included); glomeruli without ORN input keep 1.",
    "The breadth behind APL->KC is held at each base's for every arm (the lab input's; E102's at 314 on the APL16 "
    "input), as E136, E139 and E161 hold it; it is not taken again under an arm.",
    "The single-claw share: per response (KC and odor) at megamat's somata by E160's reading of record (APL on); a "
    "claw's drive E160 part W's (claw_win minus the settled pre-odor mean, positive part, APL on, before any per-claw "
    "transfer); 'carried by one claw by half or more' E160's _claws_for_half equal to 1; per wiring, the mean over the "
    "arm's wirings; on two-spike responses and, for the threshold arms, on the claws after the threshold beside.",
    "'Lowers the single-claw share by a quarter or more': the arm's mean over its wirings at or below three quarters of "
    "its base's mean on the same wirings (relative, not 0.25 absolute).",
    "'Moves the co-response toward the flies' in outcomes (c) and (d) and in 'through the single claws' is read at "
    "megamat's somata; 'free on the gate' as E161 (megamat's and validation2's baseline somata); 'the same at both "
    "bases' compares E136's class on the gate and that megamat reading.",
    "The KCs at a low concentration: E102's reading (ma [kiwi-control/diag] @ -7 of E98's extended input, two or more "
    "spikes, APL on, APL off beside; the flies' 0.050), the arm run at its APL16 read's held parameters; the base's "
    "from part I's read of B where saved, else E102's saved extended run.",
    "The bar is E139's (the family's spreads against E136's held-out half) at both bases: each arm is compared with its "
    "own base on the same wirings with the family's spreads.",
    "Part G's reads of a base wait until C1's and C2's of that base on the same wirings are done; Tom's objection is "
    "written as results/.../part_g_dropped.json, which stops every G read.",
    "Part S's list, the classes on fewer than eight wirings (none) and outcome (z)'s stopping as E161's.",
    "Part I checks the base on all four panels (the entry names megamat and APL16), and the threshold of 0 and the "
    "power of 0 on megamat and APL16.",
)


def lock_contents() -> dict:
    """The definitions the lock fixes (`write_lock`), with the quantile rule's Hz (`claw_drive_quantiles`), G1's and
    G2's weights' records and E160's lock's sha256."""
    from experiments import E160_coresponders as E160
    from experiments import E161_kc_specific_gains as E161
    q = claw_drive_quantiles()
    syn = synapse_claw_weights()
    peaks = glomerulus_peaks()
    gains = {a: drive_norm_gains(G2_POWERS[a]) for a in G2_POWERS}
    e160 = E160.LOCK_COPY
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        family="C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83)",
        wirings=dict(S=['real', 'P1', 'P2', 'M1'], T=['P3', 'P4', 'M2', 'M3']),
        panels=list(PANELS),
        bases={k: asdict(v) for k, v in BASES.items()},
        base_sources=dict(
            fam=("E161's start_point: megamat E134's megamat_held, validation2 E136's family read, the mixtures E134's "
                 "mixtures_held, APL16 the wiring's fit (E90's part B); the lab input's breadth"),
            inhadd314=(f"megamat, validation2 and the mixtures E139's reads {E139_VARIANT}_<panel>_<wiring> (E136's A1 "
                       f"model at E139's point_z('F', {RUNG:g}), each run's own pn_inhadd and pn_inhsc, the lab input's "
                       f"breadth); APL16 E102's part-B point at {RUNG:g} (its own pn_inhadd and pn_inhsc, its breadth "
                       f"E102.point_breadth, checked against the point's breadth_sha256)")),
        arms={k: asdict(v) for k, v in ARMS.items()},
        part_arms={k: list(v) for k, v in PART_ARMS.items()},
        options=dict(
            C1_C2=("fit_mb_model's claw_thr (olfsysm mp.kc.claw_thr; each claw's drive enters the KC's sum as max(x - "
                   "claw_thr, 0), spontaneous input included), passed as a model kwarg to make_fixed_param_kc_simulator "
                   "(E136's A3, E16)"),
            C0='claw_thr = 0.0 (has no effect but is recorded: returns the base)',
            N2=dict(option='fit_mb_model n_claws_active_to_spike=2 (E13)', status='not an existing option at the bases',
                    refusals=list(N2_REFUSALS)),
            G1=("fit_mb_model's _wPNKC override: the wiring's claw x bouton matrix with each claw's row times its "
                "weight from connectome_wPNKC(..., claw_weight='synapses') with the family's wiring kwargs (prat_claws, "
                "prat_boutons, multibouton_claws='first'; E27's anatomical arm)"),
            G2=("fit_mb_model's _wPNKC override: each column (bouton) times its glomerulus's gain (typical peak / "
                "peak) ** power (E20's gained_wPNKC form); power 0 (G0) returns the base"),
        ),
        quantile_rule=dict(q, definition=OPEN_POINTS[3]),
        g1=dict(n_claws=int(len(syn)), mean=float(syn.mean()), cv=float(syn.std(ddof=0) / syn.mean()),
                min=float(syn.min()), max=float(syn.max()), sha256=_sha(syn.to_numpy())),
        g2=dict(peaks={str(k): float(v) for k, v in peaks.items()}, typical_peak=typical_peak(peaks),
                median_peak_beside=float(np.median(peaks.to_numpy())), powers=dict(G2_POWERS),
                gains={a: {str(k): float(v) for k, v in g.items()} for a, g in gains.items()},
                n_stimuli=int(E161.on_hand()[0].shape[1])),
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the base's saved run's own response counts with APL on and off (E161's family_counts)",
                  note=("E139's hold as E161 rules it: the somatic threshold bisected with APL off, then one factor on "
                        "APL->KC with KC->APL and bouton->APL tied; APL->bouton and KC-KC the base's; 'cannot hold a "
                        "response rate' is E139's rule (a bracket's bound, or a rate more than E136's HOLD_TOL from its "
                        "target)"), hold_tol=0.005),
        readings=("E134's lock (kcq.stage_readings.require_lock) for every stage; the score E136's score_megamat and "
                  "score_panels under E139's measure (strength by odor; every view beside)"),
        low_concentration=dict(stimulus='ma [kiwi-control/diag] @ -7', input="E98's b1_input (the extended input)",
                               flies_on=FLIES_LOW_ON, reading=OPEN_POINTS[11]),
        single_claw_share=dict(definition=OPEN_POINTS[8], fall=SINGLE_CLAW_FALL, reading=SINGLE_CLAW_READING),
        e160=dict(lock=str(e160.relative_to(H.HERE)), lock_sha256=_sha256_file(e160),
                  provides=("run_coresponse(run, reading, wiring): the co-response at a soma reading by the reading of "
                            "record, 'value', 'error' (one-fly units), 'flies_max_error'; the exploring readings "
                            "megamat/kc_soma, apl16/on, apl16/off, validation2/k; the confirming readings (validation2/i, "
                            "validation2/j, cmix) only with this experiment's own committed claims (outcome (a) or (b)); "
                            "part W's claw drive and _claws_for_half (the single-claw share)")),
        classes=CLASSES, outcomes=OUTCOMES, predictions=PREDICTIONS, open_points=list(OPEN_POINTS),
        realism=("the four bands for every arm and wiring (any flag posted as 'Realism flag:'); named hard to defend: a "
                 "hard per-claw threshold (PN input below 40 to 70 Hz adds nothing to a claw's drive, against the graded "
                 "claw calcium); the KCs at a low concentration (flies 0.050, the family 0.015); for every arm the "
                 "somatic threshold and the APL scales after the hold, the largest spike counts and the response rates "
                 "by KC type"),
        must_not=("not a fit and not a search: no level, rule or power beyond those named is read; no measure, gate, "
                  "yardstick or class of record changes; no arm becomes a base; no glomerulus gets a factor chosen from a "
                  "KC recording; no dose of the inhibition among KCs changes"),
        time=_now(), host=_host())


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E163_lock.json and results/.../lock.json with the
    same bytes; commit the first before any read."""
    rec = lock_contents()
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E163_lock.json committed with no uncommitted change (unless not `check_git`)
    and the same bytes as results/.../lock.json; PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the rulings of 2026-12-03 15:52 (notes/E163_rulings.md, its Section 5 edits in notes/E163_rulings_edits.md), recorded
# before the first score; the lock stands byte for byte

RULINGS_COPY = H.HERE / 'experiments' / 'E163_rulings.json'
RULINGS_NAME = 'rulings.json'
RULINGS_NOTES: Tuple[str, ...] = ('notes/E163_rulings.md', 'notes/E163_rulings_edits.md')
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 15:36'
N2_NOT_READ = 'not read: not an existing option at the bases'
RULINGS: Dict[str, object] = dict(
    source=("notes/E163_rulings.md, 'Before any arm was read: the lock's open points' (planned by " + RULINGS_PLANNER
            + ", ruled 2026-12-03 15:52, before any arm was read), and its Section 5 edits, notes/E163_rulings_edits.md "
              "(applied verbatim by viki), applied by disco's code subagent"),
    lock=("the lock stands byte for byte, part I's records with it; where a ruling differs from a line of the lock (N2 in "
          "part C and in the outcomes) or adds to it (points 5, 6, 9, 11, 13 and 15), the ruling is of record"),
    points={
        '1': ("N2 is not read in this experiment: part C is C1 and C2 at both bases on T (16 reads); N2's reads keep "
              "refusing; the letters are read over C1 and C2 and the entry's chances stand; C2 is the rule's three-claw "
              "point by E16's reading on the bouton base; (d) is narrowed to a per-claw threshold up to 70 Hz; beside: "
              "the bases' single-claw share and E160's bound (2.16 at the lowest against the family's 2.85 and the "
              "flies' 1.93); nothing is put to Yang"),
        '2': ("accepted as locked: the weaker base is E139's saved setting as it was scored, E139's reads on megamat, "
              "validation2 and the mixtures, E102's point at 314 on the APL16 input with E102's breadth"),
        '3': "accepted as locked: each read starts from the base's saved run, held at that run's own two counts",
        '4': "accepted as locked: one level per arm for all wirings, 38.13 and 69.08 Hz at the weaker base",
        '5': ("made precise: megamat's class is read on the claws before the threshold; as E136 scored its threshold "
              "arm, the class with the claws after the threshold goes beside, and an arm whose class differs between "
              "the two has no class"),
        '6': ("changed: on the re-drawn wirings a claw keeps its own count (G1 there is a weight of the claw, not of the "
              "glomerulus); G1 is read on the hemibrain wiring at both bases whatever T shows: with part S's reads if "
              "sent there, else as two reads beside after part G on T; one wiring gives values and no class"),
        '7': ("accepted as locked: G2's peaks over the 55 stimuli on hand, no leave-out; the typical peak the geometric "
              "mean (128.3 Hz); the median (139.7 Hz) is not read as an arm"),
        '8': "accepted as locked: the breadth held at each base's",
        '9': ("made precise: the single-claw share as locked, on E160's reading and claw drive; a 'through the single "
              "claws' that differs on two-spike responses is a near-tie (rule 5)"),
        '10': "accepted as locked: 'a quarter or more' relative, the arm's share at most 0.75 of its base's",
        '11': ("made precise: (c), (d) and 'through the single claws' read 'moves toward the flies' at megamat's somata, "
               "validation2's baseline somata beside; the spread is the base's own over its eight wirings; beside every "
               "value E160's reading at matched response rates, a class that differs there a near-tie; 'the same at "
               "both bases' only for an arm with a class at both, otherwise its T comparisons at the two bases side by "
               "side"),
        '12': "accepted as locked: E102's reading at ma 10^-7",
        '13': ("made precise: E139's bar at both bases, as E161's point 3 reads it (megamat's spreads against E136's "
               "held-out half of record, 0.020 on the megamat stage error); the spreads against all flies beside with "
               "the classes under them, a class that differs a near-tie"),
        '14': "accepted as locked: part G after C1 and C2 of the same base on the same wirings; Tom had no objection",
        '15': ("made precise: part S and the holds as E161's; (z) stays the identity's; an arm whose holds fail on two or "
               "more T wirings at a base stops there and is reported as not held; a wiring with a failed hold counts as "
               "not fallen, and an arm with one has no class and is not 'free on the gate'; if no claw arm is held at "
               "either base, no letter is given and a planner is asked"),
        '16': ("accepted as locked: part I on all four panels; a wiring's identity before its reads (each T wiring "
               "before the T lanes reach it; P1, P2 and M1 before part S)"),
    },
    edits={
        'before_the_lanes': 'none',
        'before_the_first_score': [
            '1. the rulings\' record: experiments/E163_rulings.json with a copy at results/E163_claw_forms/rulings.json, '
            'never the lock; its sha256 in provenance_score.json and classes.json',
            '2. the letters: outcome_letter over C1 and C2 at the two bases, counting only variants with no failed '
            'hold; N2 recorded as "' + N2_NOT_READ + '"; no letter if no claw arm is held at either base',
            "3. point 13, as E161's score has it: spreads_all and the guard's all-flies spreads, the classes under them "
            "(on_T_all_flies_spreads, beside_all_flies_spreads), near_tie; also E161's check of the guard's spreads "
            'against E139\'s and of the "not readable" stages',
            "4. point 5: megamat scored again with <tag>_clawafter for C1 and C2 (E136's claws_after_threshold); a "
            "differing class gives 'no class'",
            "5. point 11: the co-response at matched response rates beside, through E160's part-M path, with the same "
            'classes under it and a near-tie flag; "the same at both bases" stays None unless a class exists at both',
            '6. point 15: a wiring with a failed hold counts as not fallen in n_fall; free_on_the_gate is False for a '
            'variant with any failed hold',
            '7. point 9: "through the single claws" also on the raw (two-spike) shares, with a near-tie flag',
        ],
        'before_g1_hemibrain_reads': [
            'a way to read one wiring (for example --wirings real)',
            'part_g_waits taking part C on T at that base as the condition',
            "G1's hemibrain rows tabled beside in the score with no class",
        ],
    },
    n2=N2_NOT_READ,
)


def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the two notes' sha256 as they stood when it was written, the lock's sha256."""
    notes = {n: _sha256_file(H.shared_dir() / n) for n in RULINGS_NOTES}
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, planner=RULINGS_PLANNER, ruled='2026-12-03 15:52', rulings=RULINGS,
        notes_sha256=notes, lock_sha256=_sha256_file(LOCK_COPY), host=_host(), time=_now(), commits=_commits()),
        default=_json_default))


def write_rulings() -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E163_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before the first score."""
    rec = rulings_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    RULINGS_COPY.write_text(txt)
    tmp = (out_dir() / RULINGS_NAME).with_name(f'.{RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, out_dir() / RULINGS_NAME)
    return rec


def require_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record: experiments/E163_rulings.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../rulings.json, its rulings the code's RULINGS; PermissionError otherwise
    (ValueError for other rulings). Its sha256 (of the file) in 'sha256'. The score refuses without it."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f'{RULINGS_COPY.name}: no rulings record yet (--part rulings, then commit it)')
    if check_git and not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(RULINGS)):
        raise ValueError("the code's RULINGS differ from the committed record")
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


# ---------------------------------------------------------------------------
# part I, the identity

def _differ(a: pd.DataFrame, b: pd.DataFrame) -> int:
    from experiments import E161_kc_specific_gains as E161
    return E161._differ(a, b)


def _differ_values(a: pd.DataFrame, b: pd.DataFrame) -> dict:
    """Two outputs compared by position (beside, for E102's saved extended runs, whose odor labels repeat
    abbreviations): the differing entries (-1 where shapes or KCs differ) and whether the column labels agree as
    strings."""
    ia, ib = (np.asarray(x.index.get_level_values(H.KC_ID_LEVEL)).astype(str) for x in (a, b))
    if a.shape != b.shape or not np.array_equal(ia, ib):
        return dict(differ=-1, labels_equal=False)
    return dict(differ=int((a.to_numpy(dtype=float) != b.to_numpy(dtype=float)).sum()),
                labels_equal=bool([str(c) for c in a.columns] == [str(c) for c in b.columns]))


def identity_check(rr: Mapping, saved) -> dict:
    """A run of the arms' path against a saved run: the differing spike counts and responses with APL on and off
    (columns by abbreviated odor; -1 where shapes, KCs or odors differ) and both holds' factors."""
    d = {f'{c}_{k}': _differ(rr['out'][c][k], saved.conditions[c][k])
         for c in ('on', 'off') for k in ('spike_counts', 'responses')}
    return dict(saved=saved.tag, source=saved.source, differ=d, thr_factor=rr['hold']['thr_factor'],
                apl_factor=rr['hold']['apl_factor'], n_sims=rr['hold']['n_sims'], targets=list(rr['targets'][:2]),
                params_equal_start=rr['params'] == rr['start_params'], seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'],
                exact=bool(all(v == 0 for v in d.values()) and rr['hold']['thr_factor'] == 1.0
                           and rr['hold']['apl_factor'] == 1.0))


def e102_extended(base: str, wiring: str) -> Optional[Dict[str, pd.DataFrame]]:
    """E102's saved extended-input run of a base on a wiring (its identity step for 'fam', its step at 314 for
    'inhadd314'; part-B layout, local, else the archive): {'on', 'off'}: responses; None if not saved."""
    from experiments import E102_antennal_lobe_normalization as E102
    from kcq import stage_readings as R
    step = E102.step_tag(E102.STEP_IDENTITY if base == 'fam' else RUNG)
    for d, prefix in ((H.HERE / 'outputs' / E102.EXPERIMENT / 'B' / step, ''),
                      (H.shared_dir() / 'data' / 'model_outputs' / E102.EXPERIMENT / 'B' / step, f'B_{step}_')):
        ps = {c: d / f'{prefix}{wiring}_{R.CONDITION_FILE[c]}_responses.parquet' for c in R.CONDITIONS}
        if all(p.exists() for p in ps.values()):
            return {c: pd.read_parquet(p) for c, p in ps.items()}
    return None


def part_identity(wiring: str = 'real', bases: Sequence[str] = tuple(BASES), panels: Sequence[str] = PANELS,
                  zero_panels: Sequence[str] = ('megamat', 'apl16'), lane: str = 'identity') -> dict:
    """Part I on one wiring: B (each base through the arms' path, `run_read`) on each of `panels` against the base's
    saved run (`base_start`: 0 differing counts and responses with APL on and off, both holds at factor 1), each saved as
    a read of B (`save_read`, part 'I'; its extended run beside the APL16 read, compared with E102's saved one where it
    exists, beside); then C0 (a threshold of 0) and G0 (G2's form at power 0, its matrix the wiring's own exactly) on
    `zero_panels` against the same saved run. Resumable check by check (a host that yields to other jobs stops it at
    any time): each exact check is kept in results/.../identity_<wiring>.partial.json with the lock's sha256 and the
    queue's commit, and a run under the same lock and commit skips it. results/.../identity_<wiring>.json (with each
    check's seconds and its process's peak memory); RuntimeError if anything differs (outcome (z): that wiring's arms
    stop)."""
    from experiments import E83_cross_wiring_fit as E83
    t0 = time.time()
    lock = require_lock()
    commits = _commits()
    part_path = out_dir() / f'identity_{wiring}.partial.json'
    prev = _read_json(part_path)
    keep = prev.get('lock_sha256') == lock['sha256'] and prev.get('queue_commit') == commits.get('queue_commit') \
        and not commits.get('queue_dirty')
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=lock['sha256'], **commits, bases={b: dict(prev['bases'].get(b, {})) if keep else {}
                                                             for b in bases})
    rec['resumed_checks'] = sorted(f'{b}/{k}' for b, rb in rec['bases'].items() for k in rb)

    def done(b, key, chk):
        rec['bases'][b][key] = chk
        if chk['exact']:
            _write_json(part_path, dict(rec, seconds=None))
        print(f"E163 identity {wiring} {b} {key}: exact {chk['exact']} {chk['differ']} ({chk['seconds']:.0f} s, "
              f"peak {chk['peak_rss_gb']} GB)", flush=True)

    for b in bases:
        rb = rec['bases'][b]
        for p in panels:
            if rb.get(f'B/{p}', {}).get('exact'):
                continue
            rr = run_read('B', b, wiring, p, label='E163 identity', lock=lock)
            chk = identity_check(rr, rr['start'])
            if rr.get('ext_record') is not None:
                chk['extended'] = rr['ext_record']
                chk['exact'] = bool(chk['exact'] and rr['ext_record']['matches_held'])
                e102 = e102_extended(b, wiring)
                if e102 is not None:
                    chk['extended_vs_e102'] = {c: _differ_values(rr['ext'][c]['responses'], e102[c])
                                               for c in ('on', 'off')}
            if chk['exact']:
                save_read(read_tag('B', b, p, wiring), rr, lane, lock, part='I')
            del rr
            gc.collect()
            done(b, f'B/{p}', chk)
        for a in ('C0', 'G0'):
            for p in zero_panels:
                if rb.get(f'{a}/{p}', {}).get('exact'):
                    continue
                rr = run_read(a, b, wiring, p, label='E163 identity', lock=lock, extended=False, claw_after=False)
                chk = identity_check(rr, rr['start'])
                if rr['arm_record']['W_sha256'] is not None:
                    chk['W_equal_wiring'] = bool(np.array_equal(rr['built'].W.to_numpy(),
                                                                E83.wiring_parts(wiring)['W'].to_numpy()))
                    chk['exact'] = bool(chk['exact'] and chk['W_equal_wiring'])
                del rr
                gc.collect()
                done(b, f'{a}/{p}', chk)
    rec['seconds'] = round(time.time() - t0, 1)
    rec['peak_rss_gb'] = _peak_rss_gb()
    rec['exact'] = bool(all(c['exact'] for rb in rec['bases'].values() for c in rb.values()))
    _write_json(out_dir() / f'identity_{wiring}.json', rec)
    if not rec['exact']:
        raise RuntimeError(f'the identity fails on {wiring}: {json.dumps(rec, default=_json_default)[:2000]}')
    return rec


# ---------------------------------------------------------------------------
# the score (E139's classes of each arm against its own base; E160's co-response; the single-claw share)

def lock_reads() -> pd.DataFrame:
    """`reads_table`'s rows read under the committed lock: the only rows the score reads."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == require_lock()['sha256']].reset_index(drop=True)


def load_variant_run(pt, claw_after: bool = False):
    """The run of an arm's read at a base for E136's score functions (`pt.arm` a variant name, `variant_name`), None if
    absent or read under another lock than the committed one; with `claw_after`, a threshold arm's megamat claws after
    the threshold."""
    from kcq import stage_readings as R
    arm, base = parse_variant(pt.arm)
    tag = read_tag(arm, base, pt.panel, pt.wiring)
    try:
        run = R.load_step3_run(f'{tag}_clawafter' if claw_after else tag, dirs=read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def register(F, names: Sequence[str]) -> None:
    """Registers each variant with E136's score functions, and E139's F_inhadd314 (the reference at 'inhadd314')."""
    _e139().register_variants(F, [E139_VARIANT])
    for v in names:
        parse_variant(v)
        F.register_variant(v, load_variant_run)


def reference_of(F, base: str) -> str:
    """The name E136's score functions read a base under: E136's FAMILY at 'fam', E139's F_inhadd314 at 'inhadd314'."""
    return F.FAMILY if base == 'fam' else BASES[base].reference


def variant_wirings(name: str, reads: pd.DataFrame) -> Tuple[str, ...]:
    """The wirings a variant is read on with all four panels: all eight, else T, else () (incomplete)."""
    from experiments import E136_stage_population_fit as F
    arm, base = parse_variant(name)
    have = set(reads.tag)
    for ws in (F.WIRINGS, F.T_WIRINGS):
        if all(read_tag(arm, base, p, w) in have for p in PANELS for w in ws):
            return tuple(ws)
    return ()


def single_claw_share(run, wiring: str, claws_run=None, raw: bool = False) -> dict:
    """Of a run's responses at megamat's somata, the share whose drive is carried by one claw by half or more
    (`single_claw_counts`): the responses by E160's reading of record (`values_at`'s responds; two or more spikes with
    `raw`), a claw's drive E160 part W's (kcq.stage_readings' `stage_changes` at the claws with APL on, the window mean
    minus the settled pre-odor mean; of `claws_run`, e.g. the claws after the threshold, where given)."""
    from experiments import E160_coresponders as E160
    from kcq import stage_readings as R
    od = list(E160.reading_odors(SINGLE_CLAW_READING))
    sc = run.conditions['on']['spike_counts']
    kc_ids = np.asarray(sc.index.get_level_values(H.KC_ID_LEVEL))
    if raw:
        resp = H.abbrev_columns(run.conditions['on']['responses']).reindex(columns=od).astype(float)
        resp.index = pd.Index(kc_ids, name=H.KC_ID_LEVEL)
    else:
        pop = E160.values_at(run, SINGLE_CLAW_READING, wiring)
        resp = pop.responds.copy()
        resp.index = pd.Index(np.asarray(resp.index.get_level_values(H.KC_ID_LEVEL) if H.KC_ID_LEVEL in
                                         (resp.index.names or []) else resp.index), name=H.KC_ID_LEVEL)
        resp = resp.reindex(index=pd.Index(kc_ids, name=H.KC_ID_LEVEL), columns=od)
    cr = run if claws_run is None else claws_run
    X = R.stage_changes(cr, 'kc_claw', 'on', od)
    return single_claw_counts(X.to_numpy(dtype=float), np.asarray(cr.meta['kc_of_claw']), kc_ids,
                              resp.fillna(False).to_numpy(dtype=float))


def low_concentration(name: str, wirings: Sequence[str]) -> pd.DataFrame:
    """The KCs at a low concentration of a variant (its APL16 reads' extended runs) or of a base's reference (B's reads
    from part I where saved, else E102's saved extended run): per wiring the response rates at E102's stimulus with
    APL on and off."""
    from experiments import E102_antennal_lobe_normalization as E102
    from kcq import stage_readings as R
    rows = []
    arm, base = parse_variant(name)
    for w in wirings:
        tag = read_tag(arm, base, 'apl16', w)
        resp = None
        for d in read_dirs():
            ps = {c: Path(d) / f'{tag}_extended_{R.CONDITION_FILE[c]}_responses.parquet' for c in R.CONDITIONS}
            if all(p.exists() for p in ps.values()):
                resp = {c: pd.read_parquet(p) for c, p in ps.items()}
                break
        src = 'read'
        if resp is None and arm == 'B':
            resp, src = e102_extended(base, w), 'E102'
        if resp is None:
            continue
        rec = dict(name=name, wiring=w, source=src)
        for c in R.CONDITIONS:
            cols = [i for i, o in enumerate(resp[c].columns) if E102.LOW_CARRYING in str(o)]
            rec[f'rate_{c}'] = float(resp[c].iloc[:, cols[0]].astype(float).mean()) if cols else float('nan')
        rows.append(rec)
    return pd.DataFrame(rows)


def _remap(d: Mapping, name: str, ref: str, family: str) -> dict:
    """{name: d[name], family: d[ref]}: a reference in the family's place, for E136's `classify`."""
    return {name: d.get(name, {}), family: d.get(ref, {})}


# the claw arms the letters are read over (the rulings' point 1: N2 is not read) and part G's, beside
CLAW_LETTER_ARMS: Tuple[str, ...] = ('C1', 'C2')
G_ARMS: Tuple[str, ...] = PART_ARMS['G']
# a variant's class that is a class (E136's), as against no class
NO_CLASSES: Tuple[Optional[str], ...] = (None, 'no class', 'not held', 'reads missing')
# the hemibrain wiring of G1's reads beside (the rulings' point 6)
HEMIBRAIN = 'real'


def failed_wirings(failed_tags: Sequence[str]) -> set:
    """The wirings of failed holds' read tags ('<arm>_<base>_<panel>_<wiring>')."""
    return {str(t).rsplit('_', 1)[1] for t in failed_tags}


def coresponse_classes(co: pd.DataFrame, name: str, ref: str, failed: Sequence[str] = (), value: str = 'error',
                       flies: str = 'flies_max_error', wirings: Optional[Sequence[str]] = None) -> dict:
    """The co-response classes of a variant against its base (E161's `coresponse_classes`, read on the error's
    absolute value, with the rulings' point 15: a wiring in `failed`, one with a failed hold, counts as not fallen),
    per reading of E161's CO_READINGS: the per-wiring changes of |error| (`value`: 'error' of record, 'matched_error'
    at matched response rates), the base's spread over its wirings (the SD of its |error|), 'moves_toward' (|error|
    falls by more than that spread on E161's CO_MOVES_ON of the eight wirings), 'moves_toward_on_T' (on every T
    wiring), 'moved_beyond_spread_T' (the mean change over T beyond the spread either way), 'at_the_flies' (the
    variant's mean |error| inside the most atypical fly's, `flies`). `wirings` (default all it has) are the variant's
    wirings read (G1's hemibrain read beside is left out of its classes on T)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    out = {}
    if not len(co) or value not in co.columns:
        return out
    bad = set(failed)
    for reading in E161.CO_READINGS:
        f = co[(co.name == ref) & (co.reading == reading)].set_index('wiring')
        a = co[(co.name == name) & (co.reading == reading)].set_index('wiring')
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
                   moves_toward=bool(len(ch) == len(F.WIRINGS) and sum(fell.values()) >= E161.CO_MOVES_ON),
                   moves_toward_on_T=bool(len(t) == len(F.T_WIRINGS) and all(fell.get(w) for w in F.T_WIRINGS)),
                   moved_beyond_spread_T=bool(len(t) == len(F.T_WIRINGS) and abs(np.mean(t)) > spread),
                   arm_mean_abs_error=float(aa.mean()), base_mean_abs_error=float(fa.mean()))
        if flies in a.columns:
            rec['at_the_flies'] = bool(rec['arm_mean_abs_error'] <= float(a[flies].abs().max()))
        out[reading] = rec
    return out


def coresponse_near_ties(record: Mapping, matched: Mapping) -> Dict[str, bool]:
    """Per reading read both ways, whether a co-response class ('moves_toward', 'moves_toward_on_T', 'at_the_flies')
    differs between the reading of record and matched response rates (the rulings' point 11: a near-tie)."""
    keys = ('moves_toward', 'moves_toward_on_T', 'at_the_flies')
    return {r: bool(any(record[r].get(k) != matched[r].get(k) for k in keys if k in record[r] or k in matched[r]))
            for r in record if r in matched}


def claw_letters(classes: Mapping[str, Mapping], identity_failed: bool,
                 arms: Sequence[str] = CLAW_LETTER_ARMS) -> dict:
    """The entry's letter over `arms` at the two bases (the rulings' point 1 and edit 2): (z) if an identity fails;
    no letter ('a planner is asked') if no variant of `arms` is held at either base (its holds failing on two or more
    T wirings, point 15), or none is free of failed holds; otherwise `outcome_letter` over the variants with no failed
    hold. Returns dict(letter, why, counted, held, variants)."""
    vs = [variant_name(a, b) for a in arms for b in BASES]
    have = [v for v in vs if v in classes]
    held = [v for v in have if classes[v].get('held')]
    counted = [v for v in held if not classes[v].get('holds_failed')]
    rec = dict(variants=vs, held=held, counted=counted, n2=N2_NOT_READ)
    if identity_failed:
        return dict(rec, letter='z', why='an identity fails')
    if not held:
        return dict(rec, letter=None, why='no claw arm is held at either base: no letter, a planner is asked')
    if not counted:
        return dict(rec, letter=None, why='every held claw variant has a failed hold: no letter, a planner is asked')
    return dict(rec, letter=outcome_letter(False, {v: classes[v] for v in counted}), why='')


def bases_side_by_side(classes: Mapping[str, Mapping], arm: str) -> dict:
    """"The same at both bases" (the rulings' point 11): `same_at_both_bases` for an arm with a class at both bases;
    otherwise None, with its T comparisons at the two bases side by side (the megamat stage error's mean change over T
    and its standard error, the co-response's mean change of |error| over T at megamat's somata, both readings)."""
    recs = {b: classes.get(variant_name(arm, b)) or {} for b in BASES}
    cls = {b: r.get('cls') for b, r in recs.items()}
    if all(c not in NO_CLASSES for c in cls.values()):
        return dict(same=same_at_both_bases(cls, {b: r.get('moves_toward') for b, r in recs.items()}), classes=cls)
    side = {}
    for b, r in recs.items():
        m = (r.get('on_T') or {}).get('megamat') or {}
        side[b] = dict(cls=cls[b], megamat_change_T=m.get('change'), megamat_se_T=m.get('se'))
        for lab, key in (('record', 'coresponse'), ('matched', 'coresponse_matched')):
            c = (r.get(key) or {}).get(SINGLE_CLAW_READING) or {}
            ch = [v for w, v in (c.get('changes') or {}).items() if w in ('P3', 'P4', 'M2', 'M3')]
            side[b][f'coresponse_change_T_{lab}'] = float(np.mean(ch)) if ch else None
    return dict(same=None, why='no class at both bases: the T comparisons side by side', side_by_side=side)


def coresponse_rows(run, reading: str, wiring: str) -> dict:
    """A saved run's co-response at a soma reading: by the reading of record (E160's hook `run_coresponse`: 'value',
    'error', 'flies_max_error', ...) and, beside, at matched response rates through E160's part-M path (`model_stats`
    of `model_values` under the reading of record: 'matched_value', 'matched_error' in the same one-fly units,
    'matched_flies_max_error', 'matched_attained_minus_fly')."""
    from experiments import E160_coresponders as E160
    rec = dict(E160.run_coresponse(run, reading, wiring))
    row, _ = E160.model_stats(E160.model_values(run, reading, wiring), reading, E160.RECORD_READING)
    rec.update(matched_value=float(row['matched_value']), matched_error=float(row['matched_error']),
               matched_flies_max_error=float(row['flies_atyp'] / row['flies_unit']),
               matched_attained_minus_fly=float(row['matched_attained_minus_fly']))
    return rec


def coresponse_table(F, names: Sequence[str], wirings_of: Mapping[str, Sequence[str]]) -> Tuple[pd.DataFrame, str]:
    """Each name's co-response at every reading of E161's CO_READINGS on its wirings (`coresponse_rows`): rows name,
    reading, wiring and the values; (empty table, why) while E160 refuses."""
    from experiments import E161_kc_specific_gains as E161
    rows = []
    try:
        E161.require_e160_lock()
        for v in names:
            for reading, panel in E161.CO_READINGS.items():
                for w in wirings_of[v]:
                    run = F.load_read(F.ReadPoint(v, panel, w, None))
                    if run is not None:
                        rows.append(dict(coresponse_rows(run, reading, w), name=v, reading=reading, wiring=w))
    except (RuntimeError, PermissionError, NotImplementedError) as e:
        return pd.DataFrame(), f'{type(e).__name__}: {e}'
    return pd.DataFrame(rows), 'read'


def single_claw_rows(F, names: Sequence[str], wirings_of: Mapping[str, Sequence[str]]) -> pd.DataFrame:
    """Each name's single-claw share at megamat's somata per wiring (`single_claw_share`): of record ('share'), on
    two-spike responses ('raw_share') and, for a threshold arm, on its claws after the threshold ('after_share')."""
    rows = []
    for v in names:
        thr = v not in [BASES[b].reference for b in BASES] and v != F.FAMILY and \
            ARMS[parse_variant(v)[0]].form == 'claw_thr'
        for w in wirings_of[v]:
            run = F.load_read(F.ReadPoint(v, 'megamat', w, None))
            if run is None:
                continue
            rec = dict(name=v, wiring=w)
            try:
                rec.update(single_claw_share(run, w))
            except (PermissionError, NotImplementedError, RuntimeError) as e:
                rec.update(why=f'{type(e).__name__}: {e}'[:300])
            rec.update({f'raw_{k}': x for k, x in single_claw_share(run, w, raw=True).items()})
            if thr and 'why' not in rec:
                after = load_variant_run(F.ReadPoint(v, 'megamat', w, None), claw_after=True)
                if after is not None:
                    rec.update({f'after_{k}': x for k, x in single_claw_share(run, w, claws_run=after).items()})
            rows.append(rec)
    return pd.DataFrame(rows)


def _mean_share(scs: pd.DataFrame, name: str, col: str, wirings: Optional[Sequence[str]] = None) -> float:
    if not len(scs) or col not in scs.columns:
        return float('nan')
    x = scs[scs.name == name].set_index('wiring')[col]
    if wirings is not None:
        x = x.reindex(list(wirings))
    return float(x.mean())


def hemibrain_beside(F, names: Sequence[str], refs: Mapping[str, str], stages: Sequence[str], reads: pd.DataFrame,
                     mega: Mapping, pv: Mapping, co: pd.DataFrame, scs: pd.DataFrame) -> pd.DataFrame:
    """G1's hemibrain reads beside (the rulings' point 6: one wiring gives values and no class): for each G1 variant
    read on all four panels of the hemibrain wiring, its values there against its base's on the same wiring and flies:
    the megamat stage error and each stage's (strength by odor, all flies), the held-out panels' errors, the
    co-response's |error| at each reading (of record and at matched rates), the single-claw share. Rows name, base,
    quantity, value, base_value, change."""
    rows = []
    for v in names:
        arm, base = parse_variant(v)
        if arm != 'G1' or not all(read_tag(arm, base, p, HEMIBRAIN) in set(reads.tag) for p in PANELS):
            continue
        ref = refs[base]
        sc = F.score_megamat(v, stages, None, (HEMIBRAIN,))
        vals = F.megamat_values(sc, stages, (HEMIBRAIN,))[HEMIBRAIN] if sc is not None else {}
        rv = (mega.get(ref) or {}).get(HEMIBRAIN) or {}
        for k in ['stage', 'downstream', *stages]:
            if k in vals:
                rows.append(dict(name=v, base=base, quantity=f'megamat/{k}', value=vals[k], base_value=rv.get(k)))
        pr = F.score_panels(v, wirings=(HEMIBRAIN,))
        pvv = F.panel_values(pr, v) if len(pr) else {}
        for key in F.SCORED_PANELS:
            a, b = (pvv.get(key) or {}).get(HEMIBRAIN), ((pv.get(ref) or {}).get(key) or {}).get(HEMIBRAIN)
            if a is not None:
                rows.append(dict(name=v, base=base, quantity='/'.join(key), value=a, base_value=b))
        if len(co):
            for (reading,), g in co[co.wiring == HEMIBRAIN].groupby(['reading']):
                for col in ('error', 'matched_error'):
                    a = g[g.name == v][col].abs()
                    b = g[g.name == ref][col].abs()
                    if len(a):
                        rows.append(dict(name=v, base=base, quantity=f'coresponse_abs_{col}/{reading}',
                                         value=float(a.iloc[0]), base_value=float(b.iloc[0]) if len(b) else None))
        for col in ('share', 'raw_share'):
            a, b = _mean_share(scs, v, col, (HEMIBRAIN,)), _mean_share(scs, ref, col, (HEMIBRAIN,))
            rows.append(dict(name=v, base=base, quantity=f'single_claw/{col}', value=a, base_value=b))
    out = pd.DataFrame(rows)
    if len(out):
        out['change'] = out['value'].astype(float) - out['base_value'].astype(float)
        out['cls'] = 'none: one wiring gives values and no class'
    return out


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score, as ruled at 15:52 (the rulings' record required; its sha256 in classes.json and
    provenance_score.json): every arm but N2 (not read: point 1) at each base read on all four panels of T (or of all
    eight wirings), through E136's score functions as a registered variant (`register`), against its own base on the
    same wirings and flies (E136's `classify` with the base in the family's place), megamat against all its flies.
    - The bar (point 13): E139's, the family's spreads against E136's held-out half, checked against E139's
      classes.json (measure and guard) within 1e-9; the spreads against all flies beside with the classes under them
      ('on_T_all_flies_spreads', 'beside_all_flies_spreads'), a class that differs a near-tie ('near_tie'); the loss's
      stages must be readable on the measure.
    - The claws after the threshold (point 5): C1's and C2's megamat scored again on their '<tag>_clawafter' runs;
      the class beside ('claws_after'), and a class that differs gives 'no class'.
    - The holds (point 15): a variant whose holds fail on two or more T wirings is 'not held' (it stops; not read on
      S); one with any failed hold has no class and is not "free on the gate"; a wiring with a failed hold counts as
      not fallen in the co-response classes.
    - The co-response (point 11): of record and at matched response rates beside (`coresponse_table`), the classes
      under both (`coresponse_classes`), a class that differs a near-tie; "moves toward the flies" at megamat's somata;
      "free on the gate" as in E161 (megamat's and validation2's baseline somata).
    - The single-claw share (point 9): of record, on two-spike responses and after the threshold beside; "through the
      single claws" both ways, a near-tie where they differ.
    - "The same at both bases" only for an arm with a class at both (`bases_side_by_side`).
    - The letter over C1 and C2 (`claw_letters`), part G's beside; N2 recorded as not read.
    - G1's hemibrain reads beside with no class (point 6; `hemibrain_beside`).
    Writes score_megamat.csv, score_megamat_clawafter.csv, score_panels.csv, score_panels_all_views.csv,
    score_apl16.csv, score_apl_effect.csv, score_coresponse.csv, score_single_claw.csv, score_low_concentration.csv,
    score_hemibrain_g1.csv, classes.json, s_variants.json, provenance_score.json."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E161_kc_specific_gains as E161
    from kcq import stage_readings as R
    t0 = time.time()
    rul = require_rulings()
    lock = require_lock()
    reads = lock_reads()
    want = [a for a in (arms or CLAW_LETTER_ARMS + G_ARMS) if ARMS[a].form != 'coincidence']
    names = [variant_name(a, b) for a in want for b in BASES if variant_wirings(variant_name(a, b), reads)]
    with _family_module() as F:
        gate = F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
        stages = tuple(F.LOSS_STAGES)
        register(F, names)
        refs = {b: reference_of(F, b) for b in BASES}
        ws_of = {**{r: tuple(F.WIRINGS) for r in refs.values()}, **{v: variant_wirings(v, reads) for v in names}}
        allv = list(refs.values()) + names
        thr_names = [v for v in names if ARMS[parse_variant(v)[0]].form == 'claw_thr']
        mega, g_mega, mega_after, g_mega_after, mrows, arows = {}, {}, {}, {}, [], []
        for v in allv:
            sc = F.score_megamat(v, stages, None, ws_of[v])
            if sc is None:
                continue
            mega[v] = F.megamat_values(sc, stages, ws_of[v])
            for w, x in mega[v].items():
                mrows.append(dict(name=v, half='all', wiring=w, **x))
            gs = F.score_megamat(v, stages, None, ws_of[v], views=None)
            if gs is not None:
                g_mega[v] = F.megamat_values(gs, stages, ws_of[v])
            if v in thr_names:
                sa = F.score_megamat(v, stages, None, ws_of[v], claw_after=True)
                ga = F.score_megamat(v, stages, None, ws_of[v], claw_after=True, views=None)
                if sa is not None and ga is not None:
                    mega_after[v] = F.megamat_values(sa, stages, ws_of[v])
                    g_mega_after[v] = F.megamat_values(ga, stages, ws_of[v])
                    for w, x in mega_after[v].items():
                        arows.append(dict(name=v, half='all', wiring=w, claws='after the threshold', **x))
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
        # the bar (point 13): megamat's spreads against E136's held-out half, as E136 scored them, on the measure and
        # in the guard; the spreads against all flies beside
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
        for lab, mine, theirs in (('measure', spreads, e139.get('spreads') or {}),
                                  ('guard', g_spreads, (e139.get('beside') or {}).get('spreads_all_views') or {})):
            for k, x in theirs.items():
                if k in mine:
                    bar_check[f'{lab}/{k}'] = abs(float(mine[k]) - float(x))
        bad = {k: d for k, d in bar_check.items() if not d <= 1e-9}
        if bad:
            raise RuntimeError(f"the bar's spreads differ from E139's classes.json by more than 1e-9: {bad}")
        apl_rows, eff_rows = [], []
        for v in allv:
            r = F.apl16_rows(v)
            if len(r):
                apl_rows.append(r.assign(name=v))
            for w in ws_of[v]:
                run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
                if run is not None:
                    eff_rows.append(dict(name=v, wiring=w, **E139.apl_effect_parts(E139.run_outputs(run))))
        apl = pd.concat(apl_rows, ignore_index=True) if apl_rows else pd.DataFrame()
        realism = {v: F.realism_of(apl[apl.name == v]) if len(apl) else {} for v in allv}
        # the co-response and the single-claw share, on each name's wirings and, for G1, the hemibrain beside
        co_ws = {v: tuple(dict.fromkeys(list(ws_of[v]) + ([HEMIBRAIN] if parse_variant(v)[0] == 'G1' and all(
            read_tag('G1', parse_variant(v)[1], p, HEMIBRAIN) in set(reads.tag) for p in PANELS) else [])))
                 if v in names else ws_of[v] for v in allv}
        co, co_status = coresponse_table(F, allv, co_ws)
        scs = single_claw_rows(F, allv, co_ws)
        lows = [low_concentration(v, ws_of[v]) for v in names] + \
            [low_concentration(f'B_{b}', ws_of[refs[b]]).assign(reference=refs[b]) for b in BASES]
        low = pd.concat([x for x in lows if len(x)], ignore_index=True) if any(len(x) for x in lows) \
            else pd.DataFrame()
        hemi = hemibrain_beside(F, names, refs, stages, reads, mega, pv, co, scs)
        classes, s_list = {}, []
        for v in names:
            arm, base = parse_variant(v)
            ref = refs[base]
            if v not in mega or ref not in mega:
                classes[v] = dict(name=v, arm=arm, base=base, cls='reads missing')
                continue
            m2, p2 = _remap(mega, v, ref, F.FAMILY), _remap(pv, v, ref, F.FAMILY)
            r2 = _remap(realism, v, ref, F.FAMILY)
            guard = dict(mega=_remap(g_mega, v, ref, F.FAMILY), panels=_remap(g_pv, v, ref, F.FAMILY),
                         spreads=g_spreads)
            guard_all = dict(guard, spreads=g_spreads_all)
            on_t = F.classify(v, stages, m2, p2, spreads, r2, {}, None, guard, wirings=F.T_WIRINGS)
            rec = dict(name=v, arm=arm, base=base, reference=ref, wirings=list(ws_of[v]), on_T=on_t,
                       on_T_all_flies_spreads=F.classify(v, stages, m2, p2, spreads_all, r2, {}, None, guard_all,
                                                         wirings=F.T_WIRINGS))
            vr = reads[(reads.arm == arm) & (reads.base == base)] if len(reads) else reads
            failed = E161.holds_failed(arm, vr, F.HOLD_TOL) if len(vr) else []
            fw = failed_wirings(failed)
            n_failed_t = len(fw & set(F.T_WIRINGS))
            rec.update(holds_failed=failed, failed_wirings=sorted(fw), held=bool(n_failed_t < len(F.T_WIRINGS) / 2))
            after = None
            if v in mega_after:
                ma2 = _remap({**mega_after, ref: mega[ref]}, v, ref, F.FAMILY)
                ga = dict(guard, mega=_remap({**g_mega_after, ref: g_mega[ref]}, v, ref, F.FAMILY))
                after = dict(on_T=F.classify(v, stages, ma2, p2, spreads, r2, {}, None, ga, wirings=F.T_WIRINGS))
            elif v in thr_names:
                after = dict(missing='no <tag>_clawafter runs on every wiring')
            if len(ws_of[v]) == len(F.WIRINGS):
                c8 = F.classify(v, stages, m2, p2, spreads, r2, {}, None, guard, wirings=F.WIRINGS)
                b8 = F.classify(v, stages, m2, p2, spreads_all, r2, {}, None, guard_all, wirings=F.WIRINGS)
                for c in (c8, b8):
                    if failed:
                        c['reasons'].append('a hold fails: ' + ', '.join(failed))
                        c['cls'] = 'no class'
                if after is not None and 'on_T' in after:
                    a8 = F.classify(v, stages, ma2, p2, spreads, r2, {}, None, ga, wirings=F.WIRINGS)
                    after['all_eight'] = a8
                    if a8['cls'] != c8['cls'] and c8['cls'] != 'no class':
                        c8['reasons'].append(f"point 5: the class with the claws after the threshold is {a8['cls']!r}")
                        c8['cls'] = 'no class'
                elif after is not None:
                    c8['reasons'].append('point 5: the claws after the threshold are not read on every wiring')
                    c8['cls'] = 'no class'
                rec.update(all_eight=c8, cls=c8['cls'], beside_all_flies_spreads=dict(cls=b8['cls'], record=b8),
                           near_tie=bool(c8['cls'] != b8['cls']))
            else:
                rec.update(cls=None, why_no_class="read on T only (the entry's part S)")
            rec['claws_after'] = after
            if not rec['held']:
                rec.update(cls='not held', why_no_class=(f'holds fail on {n_failed_t} of the T wirings at {base}: it '
                                                         'stops there (point 15)'))
            rec['coresponse'] = coresponse_classes(co, v, ref, fw, wirings=ws_of[v])
            rec['coresponse_matched'] = coresponse_classes(co, v, ref, fw, value='matched_error',
                                                           flies='matched_flies_max_error', wirings=ws_of[v])
            rec['coresponse_near_ties'] = coresponse_near_ties(rec['coresponse'], rec['coresponse_matched'])
            mv = rec['coresponse'].get(SINGLE_CLAW_READING) or {}
            rec['moves_toward'] = bool(mv.get('moves_toward')) if mv else None
            rec['moves_toward_matched'] = bool((rec['coresponse_matched'].get(SINGLE_CLAW_READING) or {})
                                               .get('moves_toward')) if mv else None
            rec['near_tie_coresponse'] = bool(rec['coresponse_near_ties'].get(SINGLE_CLAW_READING))
            moved_stage = bool(on_t['megamat'].get('complete') and abs(on_t['megamat']['change']) > spreads['stage'])
            moved_co = any(x.get('moved_beyond_spread_T') for x in rec['coresponse'].values())
            rec.update(moved_stage_on_T=moved_stage, moved_coresponse_on_T=moved_co)
            if (moved_stage or moved_co) and len(ws_of[v]) < len(F.WIRINGS) and rec['held']:
                s_list.append(v)
            c = rec.get('all_eight') or on_t
            rec['free_on_the_gate'] = bool(
                not failed and rec['coresponse']
                and all(rec['coresponse'].get(r, {}).get('moves_toward') for r in E161.CO_GATE_READINGS)
                and not c['megamat'].get('worse_than_spread') and not c['stage_worse'] and not c['panel_worse'])
            ws = list(ws_of[v])
            sh = {col: (_mean_share(scs, v, col, ws), _mean_share(scs, ref, col, ws))
                  for col in ('share', 'raw_share', 'after_share')}
            rec['single_claw'] = {col: dict(arm=a_, base=b_) for col, (a_, b_) in sh.items()}
            rec['through_the_single_claws'] = through_single_claws(bool(rec['moves_toward']), *sh['share'])
            rec['through_the_single_claws_raw'] = through_single_claws(bool(rec['moves_toward']), *sh['raw_share'])
            rec['near_tie_single_claw'] = bool(rec['through_the_single_claws'] != rec['through_the_single_claws_raw'])
            rec['realism'] = realism.get(v, {})
            classes[v] = rec
        same = {a: bases_side_by_side(classes, a) for a in want}
        idents = {p.stem.split('_', 1)[1]: _read_json(p).get('exact') for p in out_dir().glob('identity_*.json')
                  if not p.name.endswith('.partial.json')}
        identity_failed = any(x is False for x in idents.values())
        letter = claw_letters(classes, identity_failed)
        part_g = claw_letters(classes, False, G_ARMS)
        # a variant sent to part S has no class until it is read there: the letters wait on it
        for rec_, arms_ in ((letter, CLAW_LETTER_ARMS), (part_g, G_ARMS)):
            rec_['waits_on_part_S'] = sorted(v for v in s_list if parse_variant(v)[0] in arms_)
        pd.DataFrame(mrows).to_csv(out_dir() / 'score_megamat.csv', index=False)
        pd.DataFrame(arows).to_csv(out_dir() / 'score_megamat_clawafter.csv', index=False)
        panels.to_csv(out_dir() / 'score_panels.csv', index=False)
        g_panels.to_csv(out_dir() / 'score_panels_all_views.csv', index=False)
        apl.to_csv(out_dir() / 'score_apl16.csv', index=False)
        pd.DataFrame(eff_rows).to_csv(out_dir() / 'score_apl_effect.csv', index=False)
        co.to_csv(out_dir() / 'score_coresponse.csv', index=False)
        scs.to_csv(out_dir() / 'score_single_claw.csv', index=False)
        low.to_csv(out_dir() / 'score_low_concentration.csv', index=False)
        hemi.to_csv(out_dir() / 'score_hemibrain_g1.csv', index=False)
        provisional = co_status != 'read'
        out = dict(stages=list(stages), measure=F.MEASURE, stage_classes=cl, variants=names, references=refs,
                   n2=N2_NOT_READ, spreads=spreads, spreads_all_views=g_spreads, spreads_all_flies=spreads_all,
                   spreads_all_flies_all_views=g_spreads_all, spreads_bar_check_e139=bar_check,
                   coresponse_status=co_status, identities=idents, letter=letter, part_g_beside=part_g,
                   same_at_both_bases=same, s_variants=s_list, s_provisional=provisional,
                   hemibrain_g1=json.loads(hemi.to_json(orient='records')) if len(hemi) else [],
                   lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], classes=classes, time=_now(),
                   host=_host())
        _write_json(out_dir() / 'classes.json', out)
        _write_json(out_dir() / 's_variants.json', dict(
            variants=s_list, provisional=provisional, coresponse_status=co_status, time=_now(), host=_host(),
            rule=("the megamat stage error's or the co-response's (|error|) mean change over T beyond the base's spread; "
                  "not a variant that is not held (point 15); final only once the co-response is read")))
        _write_json(out_dir() / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock=lock['sha256'], rulings=rul['sha256'],
            stage_lock=R.require_lock().get('sha256'), gate_measure=gate['gate'].get('measure'),
            seconds=round(time.time() - t0, 1), host=_host(), time=_now(), variants=names, **_commits()))
    return dict(letter=letter['letter'], why=letter['why'], classes={v: c.get('cls') for v, c in classes.items()})


# ---------------------------------------------------------------------------
# the model-output archive's params.csv (no simulation; written after the final score, 2026-12-04)

# the reads' columns a variants.csv row takes from the tag's row of `reads_table` (the run's own record where the row
# lacks one): both conditions' absolute parameters, the arm's option, the hold, the targets, the response rates and
# largest counts, the KCs' mean threshold after the hold, the KCs at a low concentration and the input's hash
VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'claw_thr', 'power', 'W_sha256', 'thr_factor',
    'apl_factor', 'at_bound_thr', 'at_bound_apl', 'target_on', 'target_off', 'hold_n_sims', 'rate_on', 'rate_off',
    'max_count_on', 'max_count_off', 'thr_mean', 'low_rate_on', 'low_rate_off', 'input_sha256')
# the model's keyword arguments a row takes from its lane's provenance (the point's info['kws'] in
# provenance_read_<host>_<lane>.json): the family's builder, with the weaker base's normalization (pn_inhadd, pn_inhsc)
VARIANT_KWS: Tuple[str, ...] = ('pn_inhadd', 'pn_inhsc', 'kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response',
                                'one_row_per_claw', 'pn_claw_to_apl', 'prat_boutons', 'prat_claws',
                                'use_connectome_APL_weights')
# the suffix of a threshold arm's megamat run read with its claws after the threshold (`save_read`)
CLAW_AFTER_SUFFIX = '_clawafter'
# the suffix of an APL16 read's run on E98's extended input (`run_extended`, saved by `save_read` as
# '<tag>_extended_<on|acute_off>_<responses|spike_counts>.parquet', with no run record of its own)
EXTENDED_SUFFIX = '_extended'


def _provenance_kws() -> Dict[str, dict]:
    """Per read tag, the model's keyword arguments and the wiring's fit its lane recorded (every
    provenance_read_<host>_<lane>.json's points, part I's included)."""
    out = {}
    for p in sorted(out_dir().glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'))
    return out


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E161's `write_variants`): one row per
    run the archive holds (`arch`, default archive_dir(); read/<tag>_run.json, written there by `save_read` from every
    host and lane, part I's included). A threshold arm's megamat run read with its claws after the threshold
    ('<tag>_clawafter') is a row of its own with its read's row of `reads_table` and claws 'after the threshold'. A row
    has the tag (the files' variant name), the arm, its part and role ('identity', 'claw' or 'glomerulus gain'), the
    base and the name E136's score reads it under, the panel and wiring, the arm's form, per-claw threshold (Hz, at the
    weaker base the quantile rule's) or power, the claw x bouton matrix's sha256 (G1, G2a, G2b), the breadth behind
    APL->KC, the base's saved run the read started from, a description (kind), VARIANT_READ_COLUMNS from the read's row
    (the run's own record where the row lacks one), whether its hold held (E161's `holds_failed`, E136's HOLD_TOL), the
    model's keyword arguments and the wiring's fit from the lane's provenance (VARIANT_KWS, fit_folder, fit_tag), and
    where and when it ran. Each KC's type, claws and threshold after the hold are in the archive beside the run
    (<tag>_factors.parquet). An APL16 read's run on E98's extended input (the KCs at a low concentration, saved as
    <tag>_extended_*.parquet with no run record) is a row of its own, '<tag>_extended', with its read's parameters and
    the reading 'extended input'. Written to `out` (default variants.csv in out_dir()). A run whose read has no row in
    the reads, or a tag twice, is refused."""
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads_i = reads.set_index('tag') if len(reads) else pd.DataFrame()
    kws = _provenance_kws()
    roles = {'I': 'identity', 'C': 'claw', 'G': 'glomerulus gain'}
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        after = tag.endswith(CLAW_AFTER_SUFFIX)
        rtag = tag[:-len(CLAW_AFTER_SUFFIX)] if after else tag
        if not len(reads_i) or rtag not in reads_i.index:
            unread.append(tag)
            continue
        row = reads_i.loc[rtag]

        def get(c, default=None):
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                v = d.get(c, default)
            return v

        arm, base = str(get('arm')), str(get('base'))
        spec = dict(d.get('spec') or asdict(ARMS[arm]))
        rec = d.get('e163') or {}
        part = str(get('part', spec.get('part')))
        r = dict(tag=tag, variant=tag, arm=arm, part=part, role=roles.get(part), base=base,
                 base_reference=BASES[base].reference if base in BASES else None, panel=get('panel'),
                 wiring=get('wiring'), reading=d.get('reading', 'read'), model=d.get('model'), subdir='read',
                 form=spec.get('form'), claws=('after the threshold' if after else 'before the threshold')
                 if spec.get('form') == 'claw_thr' else None, breadth_source=rec.get('breadth_source'),
                 start_run=d.get('start_run'), start_source=d.get('start_source'))
        r['kind'] = (f"{arm} ({spec.get('description')}) at {base} ({BASES[base].description if base in BASES else ''})"
                     f" on the {r['panel']} input, wiring {r['wiring']}, at fixed scales from the base's saved run "
                     f"{r['start_run']}, both response rates held again at its own counts (E139's hold)"
                     + ('; the claws read after the threshold' if after else ''))
        for c in VARIANT_READ_COLUMNS:
            v = get(c)
            if v is None and c in VARIANT_PARAM_KEYS:
                v = (d.get('params') or {}).get(c)
            elif v is None and c.startswith('off_'):
                v = (d.get('params_off') or {}).get(c[len('off_'):])
            elif v is None and c in ('thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl', 'target_on',
                                     'target_off'):
                v = (d.get('hold') or {}).get(c)
            elif v is None and c == 'hold_n_sims':
                v = (d.get('hold') or {}).get('n_sims')
            elif v is None and c in ('claw_thr', 'power', 'W_sha256'):
                v = rec.get(c)
            r[c] = v
        one = reads[reads.tag == rtag].tail(1)
        need = {'at_bound_thr', 'at_bound_apl', 'rate_on', 'rate_off', 'frac_on_target', 'frac_off_target'}
        r['held'] = (not E161.holds_failed(arm, one, F.HOLD_TOL)) if need <= set(one.columns) else None
        k = kws.get(rtag) or {}
        r.update({c: (k.get('kws') or {}).get(c, (rec.get('kws') or {}).get(c)) for c in VARIANT_KWS})
        r.update(fit_folder=k.get('fit_folder'), fit_tag=k.get('fit_tag'), host=get('host'), lane=get('lane'),
                 time=get('time'), lock_sha256=get('lock_sha256'), queue_commit=get('queue_commit'),
                 pyolfsysm_commit=get('pyolfsysm_commit'))
        rows.append(r)
        if not after and r['panel'] == 'apl16' and \
                (arch / 'read' / f'{tag}{EXTENDED_SUFFIX}_on_spike_counts.parquet').exists():
            rows.append(dict(r, tag=f'{tag}{EXTENDED_SUFFIX}', variant=f'{tag}{EXTENDED_SUFFIX}',
                             reading="extended input (E98's b1_input: the APL16 panel's 16 odors, then the added "
                                     "stimuli; the KCs at a low concentration by E102's reading)",
                             kind=r['kind'] + "; run again at the read's held parameters on E98's extended input"))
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
    ap.add_argument('--part', required=True, choices=('lock', 'rulings', 'identity', 'read', 'score', 'variants'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--arms', nargs='+', help="--part read / score: arms, or a part's name (C, G) for its arms")
    ap.add_argument('--bases', nargs='+', default=list(BASES), choices=list(BASES))
    ap.add_argument('--wirings', default='T', help="T, S, all, or wiring labels comma-separated (e.g. real)")
    ap.add_argument('--wiring', default='real', help='--part identity: the wiring')
    ap.add_argument('--panels', nargs='+', default=list(PANELS), choices=PANELS, help='--part identity: B\'s panels')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    arms = [x for n in (a.arms or []) for x in (PART_ARMS[n] if n in PART_ARMS else (n,))]
    if a.part == 'lock':
        rec = write_lock()
        print(f"E163 lock: {LOCK_COPY} and {lock_path()} (levels at {RUNG:g}: {rec['quantile_rule']['levels']}); "
              f"commit it", flush=True)
    elif a.part == 'rulings':
        rec = write_rulings()
        print(f"E163 rulings: {RULINGS_COPY} and {out_dir() / RULINGS_NAME} (notes {rec['notes_sha256']}); commit it",
              flush=True)
    elif a.part == 'identity':
        print(json.dumps(part_identity(a.wiring, a.bases, a.panels), indent=1, default=_json_default), flush=True)
    elif a.part == 'read':
        if not arms:
            raise SystemExit('--part read needs --arms')
        with _family_module() as F:
            F.require_gate()
        part_read(a.lane, arms, a.bases, wirings_of(a.wirings), a.reverse, a.reclaim)
    elif a.part == 'score':
        print(json.dumps(part_score(arms or None), indent=1, default=_json_default), flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()

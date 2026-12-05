#!/usr/bin/env python3
"""E164, whether the model's co-responders are the KCs that APL's counted claw synapses leave under-inhibited: APL's
weights evened among KCs and over a KC's claws in the best family, as rearrangements of the counted synapses and as all
of APL's counted synapses on a KC, with the two leads of the KC-specific gains checked (experiment_priorities.md, E164;
proposed by viki 2026-12-04 09:16, planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 08:55;
claimed by hal 2026-12-04 09:17). Fixed scales with both response rates held again; no fit, no search, no gate adopted,
no setting chosen.

"The family", the classes as scored, the bar and the wirings S = real, P1, P2, M1 and T = P3, P4, M2, M3 as in E136 and
E139; the readings as in E134; the hold, a read's start and targets, the failed-hold rule, the co-response's reading
and the letter's rule are E161's as ruled (notes/E161_rulings.md: E139's hold from the family's saved run on the panel,
held at that run's own two counts; E160's `run_coresponse` through E161's `coresponse`); a variant outside a realism
band keeps no class (E136's `classify`, as in E163).

The counts (`count_tables`; Pratyush's hemibrain as the model's loader reads it: pyolfsysm's
`connectome_APL_KC_synapse_counts` on the wiring's claws, E96 and E99): for KC k with n_k claws, c_kj APL's counted
synapses on its claw j (the counts' per-claw `kept`; the family's normalized APL->KC weights are these times one
constant) and c_k their sum, a_k its calyx synapses on no claw (`no_claw`), p_k the peduncle's (`peduncle`). A
claw-count group is E99's (`claw_groups`: the KCs with the same number of claws, a group under 20 KCs pooled with the
next lower count); m_G the group's mean count per claw (the sum of c_k over G over the sum of n_k). The re-drawn wirings
keep every claw's row (KC, claw, type), so the counts and the groups are the same on all eight wirings.

The arms (ARMS; `aplkc_shape`, `arm_weights`): a shape per claw, scaled to a mean of 1 over the claws (the mean of the
family's normalized weights), in place of the counted APL->KC weights, then the family's breadth factor at its exponent
of 2 (E161's `weighted`, the family's breadth over the APL16 input); the KC->APL weights the family's except in R3:
- Q1, the placement evened: c_k / n_k on each claw;
- Q2, the amounts evened: c_kj * m_G / (c_k / n_k), each KC's amount n_k m_G placed as its counted synapses lie; a KC
  with none m_G on each claw;
- Q3, both: m_G on each claw (so Q1 * Q2 / Q3 is the counted weights, claw by claw, and Q2 and Q3 keep every group's
  total);
- X1: (c_k + a_k) / n_k on each claw; X2: (c_k + a_k + p_k) / n_k (E99's T2 and T1);
- R3: the KC->APL weights in Q3's form from their own counts (`count_tables(..., 'KC>APL')`), APL->KC the family's;
- QP1, QP2 (controls): each KC's counted claw weights (the family's normalized ones, claw j to claw j) exchanged, as a
  whole, with those of a KC of the same type and claw number (`exchanged`; seeds [QP_SEED, draw, the wiring's seed
  index]);
- D1L (part L): E161's D1 (each KC's threshold times (drive / mean drive) ** 0.5, the breadth taken again under it by
  E161's pre-pass) with the drive leaving the read panel's odors out, as E161's DL left them (`d1l_factors`);
- F (part I): the family through the arms' path (the counted shape: the family's own normalized weights).

Parts (CLI `--part`):
- lock: experiments/E164_lock.json and results/.../lock.json, byte-identical, with OPEN_POINTS (the places where the
  entry is silent and this code chose; for viki's planner before any arm is read); commit it before any read;
- a (part A, no simulation): from the family's saved megamat runs and the counts on the eight wirings, each arm's shape
  (`shape_stats`: its variance between groups, among the KCs of a group and within KCs; the claws and KCs at zero), the
  shares of the KCs, responses and co-responses by fifth of the counted amount for the claw number (`fifths`, E160's
  `class_shares`), each arm's mean amount per fifth, and how often the most strongly driven claw of a response has no
  counted synapse; each arm's predicted direction on the co-response (`predict`), written to
  experiments/E164_predictions.json and results/.../predictions.json (commit before any read);
- identity (part I): on one wiring, F through the read's path on each panel against the family's saved run (0
  differing counts and responses, both holds at factor 1), and the shapes' identities (`shape_identities`, no
  simulation); results/.../identity_<wiring>.json;
- read (parts E, L, S): `--arms E|L|S|<arm> ... --wirings T|S|all [--reverse]`; a lane runs a missing identity of a
  wiring itself before that wiring's reads (E162's `ensure_identity`), and no read runs before the committed lock and
  predictions;
- rulings: experiments/E164_rulings.json and results/.../rulings.json, byte-identical (the rulings of 10:23 on the
  lock's open points and their edits, notes/E164_rulings.md and notes/E164_rulings_edits.md; never the lock); commit
  it before the first score;
- score (part S): E161's score on this experiment's arms (`part_score`) with the entry's new classes and the rulings'
  edits (the draws on part S's list whatever T shows, each arm against the draws, (f)'s near-ties, the hemibrain
  against the seven, part L at matched response rates); refused without the committed rulings' record; part V from
  atlas's experiments/E164_part_v.py where it can read E164's arms, else 'waiting on part V';
- variants (no simulation): variants.csv for the archive's params.csv (archive_tools/archive_model_outputs.py).

Outputs: results/E164_apl_evenness_stages/ (lock.json, predictions.json, part_a_*.csv, part_a.json,
identity_<wiring>.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, prepass/ (D1L's
breadths), score_*.csv, classes.json, s_arms.json, variants.csv; part V's own files are atlas's); runs in
outputs/E164_apl_evenness_stages/read/ and data/model_outputs/E164_apl_evenness_stages/read/ (E134's step-3 layout),
each with <tag>_factors.parquet (every KC's type, claws, group, counts, weights to and from APL, threshold factor and
threshold).

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change (the weights set in place on the
built simulator as E161's were, the threshold by `kc_thr_factor`); no input factor; no KC recording enters a weight;
nothing published.

Usage (from the repository root):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E164_apl_evenness_stages --part read --lane <host> --arms E --wirings T [--reverse]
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
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E164_apl_evenness_stages'
SCRIPT = 'experiments/E164_apl_evenness_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E164_lock.json'
LOCK_NAME = 'lock.json'
PREDICTIONS_COPY = H.HERE / 'experiments' / 'E164_predictions.json'
PREDICTIONS_NAME = 'predictions.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 08:55'
ENTRY = ("experiment_priorities.md item E164 (proposed by viki 2026-12-04 09:16; moved by viki under the idle-host rule "
         "2026-12-04 09:16, planned by " + PLANNER + "; claimed by hal 2026-12-04 09:17)")
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the family's breadth exponent (E83's BREADTH_K), kept in every arm
FAMILY_EXP = 2.0
# a claw-count group with fewer KCs is pooled with the next lower count (E99's GROUP_MIN)
GROUP_MIN = 20
# QP's draws: arm -> draw (the generator's seed is [QP_SEED, draw, the wiring's seed index], as E161's KP)
QP_SEED = 164
QP_DRAWS: Dict[str, int] = {'QP1': 1, 'QP2': 2}
# D1L: E161's D1 power on the drive
D1L_POWER = 0.5
# part A's fifths and its reading
N_FIFTHS = 5
CO_READING = 'megamat/kc_soma'
# predictions: a mean relative shift of inhibition onto the co-responders below this is 'no clear direction'
PREDICTION_MIN_SHIFT = 0.02
# the APL-off condition (E161's)
APL_OFF: Dict[str, float] = {'wAPLKC_scale': 0.0, 'wAPLPN_scale': 0.0}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name.
        part: the part that reads it ('I' for F, 'E', 'L').
        aplkc: the shape behind its APL->KC weights: 'counted' (the family's normalized weights), 'Q1', 'Q2', 'Q3', 'X1',
            'X2' (`aplkc_shape`) or 'QP' (`exchanged`).
        kcapl: the KC->APL weights: 'family' or 'Q3' (R3: Q3's form from the KC->APL counts).
        thr_power: D1L's threshold factor's power on the drive (0: no threshold factor).
        role: 'identity', 'letter' (the arms the outcome is read over), 'control' or 'lead'.
        description: in plain words.
    """
    name: str
    part: str
    aplkc: str = 'counted'
    kcapl: str = 'family'
    thr_power: float = 0.0
    role: str = 'letter'
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('F', 'I', role='identity', description="the family through the arms' path"),
    ArmSpec('Q1', 'E', 'Q1', description='the placement evened: c_k / n_k on each claw'),
    ArmSpec('Q2', 'E', 'Q2', description="the amounts evened: each KC's amount n_k m_G, placed as its counted synapses "
                                         "lie (m_G on each claw of a KC with none)"),
    ArmSpec('Q3', 'E', 'Q3', description="both evened: the group's mean count per claw m_G on each claw"),
    ArmSpec('X1', 'E', 'X1', description='all counted synapses of the calyx: (c_k + a_k) / n_k on each claw'),
    ArmSpec('X2', 'E', 'X2', description="with the peduncle's: (c_k + a_k + p_k) / n_k on each claw"),
    ArmSpec('R3', 'E', 'counted', 'Q3', description="the KC->APL weights in Q3's form from their own counts, APL->KC the "
                                                    "family's"),
    ArmSpec('QP1', 'E', 'QP', role='control',
            description="each KC's counted claw weights exchanged with a KC of the same type and claw number, draw 1"),
    ArmSpec('QP2', 'E', 'QP', role='control',
            description="each KC's counted claw weights exchanged with a KC of the same type and claw number, draw 2"),
    ArmSpec('D1L', 'L', thr_power=D1L_POWER, role='lead',
            description="E161's D1 (threshold times (drive / mean drive) ** 0.5, the breadth taken again under it) with "
                        "the drive leaving the read panel's odors out"),
)}
PART_ARMS: Dict[str, Tuple[str, ...]] = {
    'I': ('F',),
    'E': ('Q1', 'Q2', 'Q3', 'X1', 'X2', 'R3', 'QP1', 'QP2'),
    'L': ('D1L',),
}
# the arms the outcome (z) to (d) is read over, and the controls
LETTER_ARMS: Tuple[str, ...] = ('Q1', 'Q2', 'Q3', 'X1', 'X2', 'R3')
CONTROL_ARMS: Tuple[str, ...] = ('QP1', 'QP2')
# the arms whose APL-off runs are the family's by construction (they change only weights to or from APL)
APL_OFF_FAMILY_ARMS: Tuple[str, ...] = PART_ARMS['E']
SHAPES: Tuple[str, ...] = ('counted', 'Q1', 'Q2', 'Q3', 'X1', 'X2')


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results' in tests


def out_dir() -> Path:
    """<shared>/results/E164_apl_evenness_stages/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E164_apl_evenness_stages/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E164_apl_evenness_stages/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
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
    df.to_parquet(tmp)
    os.replace(tmp, path)


def _sha(x) -> str:
    a = np.ascontiguousarray(np.asarray(x, dtype=float), dtype='<f8')
    return hashlib.sha256(a.tobytes()).hexdigest()


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _peak_rss_gb() -> float:
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def _family_module():
    """E136's module with its measure set to E139's (strength by odor alone; restored by the caller's context)."""
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def read_tag(arm: str, panel: str, wiring: str) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'Q3_megamat_P3'."""
    if arm not in ARMS or panel not in PANELS:
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


# ---------------------------------------------------------------------------
# pure pieces (no simulation; the tests plant tables)

def claw_groups(n_claws) -> np.ndarray:
    """Each KC's claw-count group (E99's `claw_groups` with GROUP_MIN), labelled by the group's lowest claw count."""
    from experiments.E99_apl_weight_evenness import claw_groups as g99
    return g99(np.asarray(n_claws), GROUP_MIN)


def _per_kc(kc: pd.DataFrame, claws: pd.DataFrame) -> Tuple[pd.DataFrame, np.ndarray]:
    """`kc` indexed by kc_id with c_k recomputed from the claws ('c': the claws' kept summed) and the claws' KC ids;
    ValueError where the tables disagree (KCs, claw numbers, or c_k against the per-KC kept)."""
    k = kc.set_index('kc_id') if 'kc_id' in kc.columns else kc.copy()
    if k.index.has_duplicates:
        raise ValueError('the per-KC table has a KC twice')
    kc_of = claws['kc_id'].to_numpy()
    n = pd.Series(kc_of).value_counts()
    if set(n.index) != set(k.index):
        raise ValueError("the per-KC table's KCs are not the claws'")
    if not np.array_equal(n.reindex(k.index).to_numpy(dtype=float), k['n_claws'].to_numpy(dtype=float)):
        raise ValueError("the per-KC table's claw counts are not the claws'")
    c = pd.Series(claws['kept'].to_numpy(dtype=float)).groupby(kc_of).sum().reindex(k.index)
    if 'kept' in k.columns and not np.allclose(c.to_numpy(), k['kept'].to_numpy(dtype=float), rtol=0, atol=1e-9):
        raise ValueError("the claws' counts do not sum to the per-KC kept")
    k = k.copy()
    k['c'] = c.to_numpy(dtype=float)
    if 'group' not in k.columns:
        k['group'] = claw_groups(k['n_claws'].to_numpy())
    return k, kc_of


def group_mean_per_claw(kc: pd.DataFrame, claws: pd.DataFrame, amount: str = 'c') -> pd.Series:
    """m_G per KC id: the sum of `amount` (default c_k) over the KC's claw-count group over the sum of n_k there."""
    k, _ = _per_kc(kc, claws)
    sa = k[amount].astype(float).groupby(k['group']).sum()
    sn = k['n_claws'].astype(float).groupby(k['group']).sum()
    return (sa / sn).reindex(k['group'].to_numpy()).set_axis(k.index)


def aplkc_shape(name: str, kc: pd.DataFrame, claws: pd.DataFrame, normalize: bool = True) -> np.ndarray:
    """A shape per claw (the claws' order) from a wiring's per-KC table (kc_id, n_claws, kept, no_claw, peduncle; group
    optional) and per-claw table (kc_id, kept: c_kj): 'counted' c_kj; 'Q1' c_k / n_k; 'Q2' c_kj m_G / (c_k / n_k) (m_G
    on each claw of a KC with c_k = 0); 'Q3' m_G; 'X1' (c_k + a_k) / n_k; 'X2' (c_k + a_k + p_k) / n_k. With
    `normalize`, scaled to a mean of 1 over the claws (Q1, Q2 and Q3 have the counted mean before, so one factor
    serves all four)."""
    k, kc_of = _per_kc(kc, claws)
    n = k['n_claws'].astype(float)
    c = k['c']
    kept = claws['kept'].to_numpy(dtype=float)
    mG = group_mean_per_claw(k.reset_index(), claws)
    per = (c / n).reindex(kc_of).to_numpy(dtype=float)
    mg = mG.reindex(kc_of).to_numpy(dtype=float)
    if name == 'counted':
        x = kept.copy()
    elif name == 'Q1':
        x = per
    elif name == 'Q2':
        with np.errstate(divide='ignore', invalid='ignore'):
            x = np.where(per > 0, kept * mg / np.where(per > 0, per, 1.0), mg)
    elif name == 'Q3':
        x = mg
    elif name in ('X1', 'X2'):
        tot = c + k['no_claw'].astype(float) + (k['peduncle'].astype(float) if name == 'X2' else 0.0)
        x = (tot / n).reindex(kc_of).to_numpy(dtype=float)
    else:
        raise ValueError(f'unknown shape {name!r}')
    if (x < 0).any() or not np.isfinite(x).all():
        raise ValueError(f'{name}: the shape must be finite and not negative')
    if not normalize:
        return x
    m = float(x.mean())
    if not m > 0:
        raise ValueError(f'{name}: the shape is zero on every claw')
    return x / m


def exchanged(values: np.ndarray, kc: pd.DataFrame, claws: pd.DataFrame, seed) -> np.ndarray:
    """QP: per-claw `values` (the claws' order) exchanged among KCs as wholes: within each group of KCs with one type
    and one number of claws (`kc`'s kc_type and n_claws), KC k gets, claw j for claw j in the claws' order within the
    KC, the values of KC p(k) for a permutation p of the group (numpy's default_rng(seed), groups in sorted order, KCs
    in `kc`'s order). The amounts are kept within type and claw number; who holds them changes."""
    k, kc_of = _per_kc(kc, claws)
    v = np.asarray(values, dtype=float).ravel()
    if v.size != len(kc_of):
        raise ValueError(f'{v.size} values for {len(kc_of)} claws')
    rows = pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).to_dict()
    rng = np.random.default_rng(seed)
    out = v.copy()
    keys = pd.DataFrame({'t': k['kc_type'].astype(str).to_numpy(), 'n': k['n_claws'].astype(int).to_numpy()},
                        index=k.index)
    for _, ids in sorted(keys.groupby(['t', 'n']).groups.items()):
        ids = list(ids)
        p = rng.permutation(len(ids))
        for i, kid in enumerate(ids):
            out[rows[kid]] = v[rows[ids[p[i]]]]
    return out


def variance_split(x: np.ndarray, kc_of_claw: np.ndarray, group_of_claw: np.ndarray) -> dict:
    """E99's `variance_split` of a per-claw shape: between the claw-count groups, among the KCs of a group and within
    KCs, relative to the squared mean."""
    from experiments.E99_apl_weight_evenness import variance_split as v99
    return v99(x, kc_of_claw, group_of_claw)


def shape_stats(x: np.ndarray, kc: pd.DataFrame, claws: pd.DataFrame) -> dict:
    """Part A's row of a per-claw shape: the variance split (between groups, among the KCs of a group, within KCs), the
    CV per claw, the shares of claws and of KCs at zero, the CV of the KCs' amounts among the KCs of a group (the mean
    over groups, KC-weighted) and over all KCs."""
    k, kc_of = _per_kc(kc, claws)
    x = np.asarray(x, dtype=float)
    split = variance_split(x, kc_of, k['group'].reindex(kc_of).to_numpy())
    tot = pd.Series(x).groupby(kc_of).sum().reindex(k.index)
    g = k['group']
    cv_in = tot.groupby(g).agg(lambda s: float(s.std(ddof=0) / s.mean()) if s.mean() > 0 else np.nan)
    wts = g.value_counts().reindex(cv_in.index).astype(float)
    ok = cv_in.notna()
    return dict(mean=float(x.mean()), **split, per_claw_cv=float(x.std() / x.mean()),
                claws_zero_share=float((x == 0).mean()), kcs_zero_share=float((tot.to_numpy() == 0).mean()),
                kc_cv_within_groups=float(np.average(cv_in[ok], weights=wts[ok])) if ok.any() else np.nan,
                kc_cv=float(tot.std(ddof=0) / tot.mean()))


def counted_fifths(kc: pd.DataFrame, claws: pd.DataFrame) -> pd.Series:
    """Each KC's fifth (1, the least counted APL for its claw number, to 5) of its counted amount per claw relative to
    its group's, (c_k / n_k) / m_G, by rank over all KCs with ties broken in the KCs' order (E99's `_rank_fifths`),
    indexed by KC id."""
    from experiments.E99_apl_weight_evenness import _rank_fifths
    k, _ = _per_kc(kc, claws)
    mG = group_mean_per_claw(k.reset_index(), claws)
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = (k['c'] / k['n_claws'].astype(float) / mG).to_numpy(dtype=float)
    return pd.Series(_rank_fifths(np.nan_to_num(rel, nan=0.0)), index=k.index, name='fifth')


def coresponse_shift(amount: pd.Series, n_odors: pd.Series) -> dict:
    """How much of a weighting falls on the co-responders: per KC its amount relative to the mean over KCs (u_k), and
    the means of u_k weighted by each KC's co-responses (k (k - 1) / 2 at k odors) and by its responses (k): 'co',
    'resp', and 'index' = co / resp (above 1: the co-responders get more than the responders' average)."""
    a = amount.astype(float)
    k = n_odors.reindex(a.index).astype(float).fillna(0.0)
    u = a / a.mean()
    co = k * (k - 1) / 2
    m_co = float((co * u).sum() / co.sum()) if co.sum() > 0 else np.nan
    m_r = float((k * u).sum() / k.sum()) if k.sum() > 0 else np.nan
    return dict(co=m_co, resp=m_r, index=m_co / m_r if m_r and np.isfinite(m_r) else np.nan)


def effective_amount(w: np.ndarray, driven: np.ndarray, kc_of_claw: np.ndarray, index: pd.Index) -> pd.Series:
    """Each KC's APL->KC weight on the claws an odor drives, averaged over the odors: per-claw weights `w` (the claws'
    order) times `driven` (claws x odors, 1 where the claw's drive with APL off is positive), summed over the KC's
    claws, the mean over the odors; indexed by `index` (KC ids). Each claw is clipped at zero after APL's inhibition
    (olfsysm's default), so weight on a claw the odor does not drive inhibits nothing at that odor."""
    m = np.asarray(w, dtype=float)[:, None] * np.asarray(driven, dtype=float)
    t = pd.DataFrame(m).groupby(np.asarray(kc_of_claw)).sum().mean(axis=1)
    return t.reindex(index)


def predict_direction(shift: float, min_shift: float = PREDICTION_MIN_SHIFT) -> str:
    """A prediction from the mean relative shift of the co-response index against the family's: 'falls (toward the
    flies)' where inhibition moves onto the co-responders by `min_shift` or more, 'rises (away from the flies)' where
    it moves off them by as much, else 'no clear direction'."""
    if not np.isfinite(shift):
        return 'not predicted'
    if shift >= min_shift:
        return 'falls (toward the flies)'
    if shift <= -min_shift:
        return 'rises (away from the flies)'
    return 'no clear direction'


# ---------------------------------------------------------------------------
# the counts on a wiring

_C: Dict[object, object] = {}


def count_tables(wiring: str = 'real', direction: str = 'APL>KC') -> Tuple[pd.DataFrame, pd.DataFrame]:
    """(per KC, per claw) of a wiring's counts in one direction ('APL>KC', E10's `aplkc_flat_counts`, or 'KC>APL',
    pyolfsysm's `connectome_APL_KC_synapse_counts`), on the claws of the family's normalized weights (E83's
    `wiring_parts`), in their order: per KC kc_id, kc_type, n_claws, kept (c_k), no_claw (a_k), peduncle (p_k), the
    counts' other columns, group (E99's); per claw kc_id, claw_id, kc_type, kept (c_kj), wnorm (the family's normalized
    weight in that direction). Cached per process."""
    key = ('counts', wiring, direction)
    if key not in _C:
        from experiments import E10_joint_fit as J
        from experiments import E83_cross_wiring_fit as E83
        from pyolfsysm.mb_model import connectome_APL_KC_synapse_counts
        wn = E83.wiring_parts(wiring)['wnorm']['wAPLKC' if direction == 'APL>KC' else 'wKCAPL']
        if direction == 'APL>KC':
            per_kc, per_claw = J.aplkc_flat_counts(wn.index)
        elif direction == 'KC>APL':
            per_kc, per_claw = connectome_APL_KC_synapse_counts(wn.index, 'KC>APL')
        else:
            raise ValueError(f'{direction=}')
        ix = wn.index
        claws = pd.DataFrame({'kc_id': np.asarray(ix.get_level_values(H.KC_ID_LEVEL)),
                              'claw_id': np.asarray(ix.get_level_values('claw_id')),
                              'kc_type': np.asarray(ix.get_level_values(H.KC_TYPE_LEVEL)).astype(str),
                              'kept': per_claw.reindex(ix).to_numpy(dtype=float) if not per_claw.index.equals(ix)
                              else per_claw.to_numpy(dtype=float),
                              'wnorm': wn.to_numpy(dtype=float)})
        kc = per_kc.copy()
        kc.index = kc.index.rename('kc_id')
        kc = kc.reset_index()
        types = claws.drop_duplicates('kc_id').set_index('kc_id')['kc_type']
        kc['kc_type'] = types.reindex(kc['kc_id']).to_numpy()
        kc['group'] = claw_groups(kc['n_claws'].to_numpy())
        _per_kc(kc, claws)
        _C[key] = (kc, claws)
    kc, claws = _C[key]
    return kc.copy(), claws.copy()


def qp_seed(arm: str, wiring: str) -> List[int]:
    """QP's seed on a wiring: [QP_SEED, the draw, E136's seed index of the wiring]."""
    from experiments import E136_stage_population_fit as F
    return [QP_SEED, QP_DRAWS[arm], int(F.seed_index(wiring))]


def base_weights(arm: str, wiring: str) -> Tuple[pd.Series, pd.Series]:
    """An arm's per-claw APL->KC and KC->APL weights before the breadth factor, on the family's normalized weights'
    claws: 'counted' the family's normalized APL->KC weights themselves; a shape (`aplkc_shape`) times their mean; QP
    the family's normalized weights exchanged (`exchanged`); KC->APL the family's normalized weights, or (R3) Q3's
    form of the KC->APL counts times the family's KC->APL mean."""
    from experiments import E83_cross_wiring_fit as E83
    spec = ARMS[arm]
    wn = E83.wiring_parts(wiring)['wnorm']
    wa0, wk0 = wn['wAPLKC'], wn['wKCAPL']
    if spec.aplkc == 'counted':
        wa = wa0
    elif spec.aplkc == 'QP':
        kc, claws = count_tables(wiring)
        wa = pd.Series(exchanged(wa0.to_numpy(dtype=float), kc, claws, qp_seed(arm, wiring)), index=wa0.index)
    else:
        kc, claws = count_tables(wiring)
        wa = pd.Series(aplkc_shape(spec.aplkc, kc, claws) * float(wa0.mean()), index=wa0.index)
    if spec.kcapl == 'family':
        wk = wk0
    elif spec.kcapl == 'Q3':
        kc2, claws2 = count_tables(wiring, 'KC>APL')
        wk = pd.Series(aplkc_shape('Q3', kc2, claws2) * float(wk0.mean()), index=wk0.index)
    else:
        raise ValueError(f'{spec.kcapl=}')
    return wa, wk


def d1l_kept(stimuli: pd.DataFrame, panel_odors: Sequence[str]) -> List[str]:
    """D1L's kept stimuli for a read panel (E161's DL rule, `kept_stimuli`: a stimulus of the odors on hand left out
    when its abbreviation is among `panel_odors`, at any concentration, and a mixture when a single odor of its session
    is); RuntimeError if a kept stimulus is one of the panel's odors (the drive must never hold them)."""
    E161 = _e161()
    keep = E161.kept_stimuli(stimuli, panel_odors)
    ab = dict(zip(stimuli['key'].astype(str), stimuli['abbrev'].astype(str)))
    bad = [x for x in keep if ab[str(x)] in set(map(str, panel_odors))]
    if bad:
        raise RuntimeError(f"D1L's drive would hold the read panel's odors: {bad}")
    return keep


def d1l_drive(wiring: str, panel: str) -> Tuple[List[str], pd.Series, pd.Series]:
    """D1L's drive for a read panel: (the kept stimuli, `d1l_kept` of E161's odors on hand without
    `panel_abbrevs(panel)`; each KC's drive over them, E161's `kc_drive`, the window mean with APL off; its evoked part
    beside), indexed as E161's `kc_meta`."""
    E161 = _e161()
    meta = E161.kc_meta(wiring)
    keep = d1l_kept(E161.on_hand()[1], E161.panel_abbrevs(panel))
    drive = E161.kc_drive(wiring, keep).reindex(meta.index)
    drive_ev = E161.kc_drive(wiring, keep, 'evoked').reindex(meta.index)
    return keep, drive, drive_ev


def d1l_factors(wiring: str, panel: str) -> dict:
    """D1L's per-KC factors for a read panel (E161's D1 with the drive leaving the panel's odors out, E161's DL rule):
    the kept stimuli and the drive over them (`d1l_drive`), the threshold factor (drive / mean) ** D1L_POWER, and the
    breadth taken again under it (E161's `prepass_breadth`, cached in this experiment's results/.../prepass/). Returns
    dict(keep, drive, drive_evoked, thr_factor, breadth, prepass)."""
    E161 = _e161()
    keep, drive, drive_ev = d1l_drive(wiring, panel)
    thr = E161.power_factor(drive, D1L_POWER)
    breadth, prep = E161.prepass_breadth(wiring, thr, f'drive{D1L_POWER:g}_without_{panel}', root=out_dir(),
                                         label='E164')
    return dict(keep=keep, drive=drive, drive_evoked=drive_ev, thr_factor=thr, breadth=breadth, prepass=prep)


def arm_factors(arm: str, wiring: str, panel: str) -> dict:
    """An arm's weights and factors on a wiring for a read panel: 'wAPLKC', 'wKCAPL' (the unscaled per-claw weights the
    simulator takes: `base_weights`' APL->KC times the breadth factor at FAMILY_EXP of the family's breadth, or D1L's
    breadth taken again), 'breadth', 'thr_factor' (None or per KC), 'keep', 'prepass', and 'table' (one row per KC of
    the model: kc_type, n_claws, group, c, a, p, the fifth of the counted amount, breadth, the summed weights to and
    from APL, thr_factor, drive)."""
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    spec = ARMS[arm]
    Pp = E83.wiring_parts(wiring)
    meta = E161.kc_meta(wiring)
    breadth = Pp['breadth'].astype(float)
    wa0, wk = base_weights(arm, wiring)
    keep, thr, prep, drive = None, None, None, None
    if spec.thr_power:
        d = d1l_factors(wiring, panel)
        keep, thr, prep, drive, breadth = d['keep'], d['thr_factor'], d['prepass'], d['drive'], d['breadth']
    wa = E161.weighted(wa0, breadth, FAMILY_EXP)
    kc, claws = count_tables(wiring)
    k = kc.set_index('kc_id').reindex(meta.index)
    tab = meta.copy()
    tab['group'] = k['group'].to_numpy()
    tab['c'], tab['a'], tab['p'] = (k[c].to_numpy(dtype=float) for c in ('kept', 'no_claw', 'peduncle'))
    tab['fifth'] = counted_fifths(kc, claws).reindex(meta.index).to_numpy()
    tab['breadth'] = breadth.reindex(meta.index).to_numpy()
    tab['wAPLKC_kc'] = wa.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(meta.index).to_numpy()
    tab['wAPLKC_kc_before_breadth'] = wa0.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(meta.index).to_numpy()
    tab['wKCAPL_kc'] = wk.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(meta.index).to_numpy()
    tab['thr_factor'] = 1.0 if thr is None else thr.reindex(meta.index).to_numpy()
    tab['drive'] = np.nan if drive is None else drive.to_numpy()
    return dict(wAPLKC=wa, wKCAPL=wk, breadth=breadth, thr_factor=thr, keep=keep, prepass=prep, meta=meta,
                table=tab)


# ---------------------------------------------------------------------------
# the model of an arm, its hold and its read (E161's path)

def start_point(wiring: str, panel: str):
    """A read's start: E161's `start_point` (the family's saved run on the panel and wiring and its APL-on
    parameters)."""
    return _e161().start_point(wiring, panel)


def build_arm(arm: str, wiring: str, panel: str, params: Mapping[str, float], fac: Optional[dict] = None):
    """An arm's model on a wiring and a panel's input at `params` (E134's `build_family`, E83's builder with the lab
    input's breadth), its unscaled APL->KC and KC->APL weights then set in place to the arm's (`arm_factors`, as E161's
    `build_arm` sets them) and its simulator taking D1L's threshold factor (`kc_thr_factor`). Returns (Built,
    factors)."""
    from experiments import E134_population_baseline as B
    fac = fac if fac is not None else arm_factors(arm, wiring, panel)
    built = B.build_family(wiring, panel, dict(params))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    for name, w in (('wAPLKC_unscaled', fac['wAPLKC']), ('wKCAPL_unscaled', fac['wKCAPL'])):
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
    thr = fac['thr_factor']
    if thr is not None:
        f = thr.reindex(fac['meta'].index).to_numpy(dtype=float)
        built.sim = partial(built.sim, kc_thr_factor=f)
    built.info.update(arm=arm, e164_weights_sha256=dict(wAPLKC=_sha(fac['wAPLKC'].to_numpy()),
                                                        wKCAPL=_sha(fac['wKCAPL'].to_numpy())),
                      e164_thr_factor_sha256=None if thr is None else _sha(thr.to_numpy()))
    return built, fac


def run_read(arm: str, wiring: str, panel: str, label: str = 'E164') -> dict:
    """One read without claiming or saving, as E161's `run_read`: the arm built from the family's saved run on the
    panel (`start_point`), both rates held at that run's own response counts (E161's `family_counts` and `hold_arm`:
    E139's hold), both conditions run with every stage saved (E134's `run_stages`, which must give the hold's outputs
    exactly). Returns dict(out, hold, params, params_off, targets, read_targets, fac, built, start_run, start_params,
    thresholds, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    with _family_module() as F:
        lock = R.require_lock()
        p0, start = start_point(wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, fac = build_arm(arm, wiring, panel, p0)
    if len(fac['meta']) * orn.shape[1] != size:
        raise RuntimeError(f"{arm} {panel} {wiring}: the family's saved run has {size} entries")
    hold = E161.hold_arm(built, p0, targets[:2], size, label=f'{label} {read_tag(arm, panel, wiring)}')
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{arm} {panel} {wiring} {c}: the saved run differs from the hold's outputs")
    mp, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, fac=fac,
                built=built, start_run=start, thresholds=thr, start_params=p0, seconds=round(time.time() - t0, 1),
                peak_rss_gb=_peak_rss_gb())


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def _rates_by_type(responses: pd.DataFrame) -> Dict[str, float]:
    if H.KC_TYPE_LEVEL not in responses.index.names:
        return {}
    r = responses.astype(float) > 0.5
    return {str(t): float(g.to_numpy().mean()) for t, g in r.groupby(level=H.KC_TYPE_LEVEL)}


def save_read(arm: str, wiring: str, panel: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet beside (`arm_factors`'
    table with each KC's threshold after the hold), its row in reads_<host>_<lane>.csv and its provenance
    (H.model_provenance) in provenance_read_<host>_<lane>.json. Returns the row."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    tag = read_tag(arm, panel, wiring)
    out, hold, p, poff, built, fac = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built'], rr['fac']
    t_off, t_on, f_off, f_on = rr['targets']
    spec = ARMS[arm]
    tab = fac['table'].copy()
    tab['threshold'] = rr['thresholds'] if len(rr['thresholds']) == len(tab) else np.nan
    info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, spec=asdict(spec), params=p,
                params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                hold_form=_e161().HOLD_FORM,
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                keep=fac['keep'], prepass=fac['prepass'], lock_sha256=lock['sha256'],
                predictions_sha256=_sha256_file(PREDICTIONS_COPY) if PREDICTIONS_COPY.exists() else None, tag=tag,
                host=_host(), lane=lane, time=_now(),
                **{k: v for k, v in built.info.items() if str(k).startswith('e164_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
    row = dict(tag=tag, arm=arm, part=spec.part, role=spec.role, panel=panel, wiring=wiring,
               hold_form=_e161().HOLD_FORM, **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()})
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
               wAPLKC_kc_cv=float(tab.wAPLKC_kc.std() / tab.wAPLKC_kc.mean()),
               wAPLKC_kc_before_breadth_cv=float(tab.wAPLKC_kc_before_breadth.std()
                                                 / tab.wAPLKC_kc_before_breadth.mean()),
               wKCAPL_kc_cv=float(tab.wKCAPL_kc.std() / tab.wKCAPL_kc.mean()),
               claws_zero_share=float((fac['wAPLKC'].to_numpy() == 0).mean()),
               kcs_zero_share=float((tab.wAPLKC_kc.to_numpy() == 0).mean()),
               weights_sha256=_sha(fac['wAPLKC'].to_numpy()), kcapl_sha256=_sha(fac['wKCAPL'].to_numpy()),
               breadth_sha256=_sha(tab.breadth.to_numpy()), n_kept=None if fac['keep'] is None else len(fac['keep']),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read of one arm on one wiring and panel, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`;
    None if done or claimed elsewhere; released on failure): `run_read`, then `save_read`. RuntimeError before any
    claim while the lock or the predictions are not committed, or the wiring's identity is not exact under the
    committed lock (`identity_waits`)."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    require_predictions()
    why = identity_waits(wiring, lock)
    if why:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E164 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, wiring, panel)
        row = save_read(arm, wiring, panel, rr, lane, lock)
        print(f"E164 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


# ---------------------------------------------------------------------------
# part I, the identity

def shape_identities(wiring: str = 'real', tol: float = 1e-12) -> dict:
    """The shapes' identities on a wiring, without a simulation: the counted shape is the family's normalized weights
    (within `tol`, relative); Q1 * Q2 / Q3 is the counted shape claw by claw; Q1, Q2 and Q3 keep every claw-count
    group's total; X1's and X2's sums per KC are the counts' (c_k + a_k, c_k + a_k + p_k, in the shapes' unit); Q1's
    sums per KC are c_k; each QP draw keeps the multiset of KC weight vectors within every type and claw number and
    changes some; R3's KC->APL weights keep every group's total of the KC->APL counts; F's APL->KC weights are the
    family's exactly (`base_weights` returns the normalized weights themselves)."""
    from experiments import E83_cross_wiring_fit as E83
    kc, claws = count_tables(wiring)
    k, kc_of = _per_kc(kc, claws)
    wn = E83.wiring_parts(wiring)['wnorm']
    raw = {s: aplkc_shape(s, kc, claws, normalize=False) for s in SHAPES}
    nrm = {s: aplkc_shape(s, kc, claws) for s in SHAPES}
    cnt = nrm['counted']
    rec = dict(wiring=wiring, n_claws=int(len(claws)), n_kcs=int(len(k)),
               n_groups=int(k['group'].nunique()), groups=sorted(int(g) for g in k['group'].unique()))
    rec['counted_is_family'] = bool(np.allclose(cnt, wn['wAPLKC'].to_numpy() / wn['wAPLKC'].mean(), rtol=tol, atol=0))
    rec['q1_q2_over_q3_is_counted'] = bool(np.allclose(nrm['Q1'] * nrm['Q2'] / nrm['Q3'], cnt, rtol=tol, atol=tol))
    gt = {s: pd.Series(raw[s]).groupby(k['group'].reindex(kc_of).to_numpy()).sum() for s in SHAPES}
    rec['group_totals_kept'] = {s: bool(np.allclose(gt[s].to_numpy(), gt['counted'].to_numpy(), rtol=tol, atol=0))
                                for s in ('Q1', 'Q2', 'Q3')}
    sums = {s: pd.Series(raw[s]).groupby(kc_of).sum().reindex(k.index) for s in ('Q1', 'X1', 'X2')}
    rec['q1_sums_are_c'] = bool(np.allclose(sums['Q1'], k['c'], rtol=tol, atol=1e-9))
    rec['x1_sums_are_counts'] = bool(np.allclose(sums['X1'], k['c'] + k['no_claw'], rtol=tol, atol=1e-9))
    rec['x2_sums_are_counts'] = bool(np.allclose(sums['X2'], k['c'] + k['no_claw'] + k['peduncle'], rtol=tol,
                                                 atol=1e-9))
    rec['qp'] = {a: qp_check(wn['wAPLKC'].to_numpy(dtype=float),
                             exchanged(wn['wAPLKC'].to_numpy(dtype=float), kc, claws, qp_seed(a, wiring)), kc, claws)
                 for a in QP_DRAWS}
    kc2, claws2 = count_tables(wiring, 'KC>APL')
    k2, kc_of2 = _per_kc(kc2, claws2)
    r3 = aplkc_shape('Q3', kc2, claws2, normalize=False)
    g2 = k2['group'].reindex(kc_of2).to_numpy()
    rec['r3_group_totals_kept'] = bool(np.allclose(pd.Series(r3).groupby(g2).sum().to_numpy(),
                                                   pd.Series(claws2['kept'].to_numpy()).groupby(g2).sum().to_numpy(),
                                                   rtol=tol, atol=0))
    rec['r3_counted_is_family'] = bool(np.allclose(aplkc_shape('counted', kc2, claws2),
                                                   wn['wKCAPL'].to_numpy() / wn['wKCAPL'].mean(), rtol=tol, atol=0))
    fa, fk = base_weights('F', wiring)
    rec['f_weights_are_family'] = bool(np.array_equal(fa.to_numpy(), wn['wAPLKC'].to_numpy())
                                       and np.array_equal(fk.to_numpy(), wn['wKCAPL'].to_numpy()))
    rec['shapes_sha256'] = {s: _sha(nrm[s]) for s in SHAPES}
    rec['exact'] = bool(rec['counted_is_family'] and rec['q1_q2_over_q3_is_counted']
                        and all(rec['group_totals_kept'].values()) and rec['q1_sums_are_c']
                        and rec['x1_sums_are_counts'] and rec['x2_sums_are_counts']
                        and all(q['kept'] and q['changed'] for q in rec['qp'].values())
                        and rec['r3_group_totals_kept'] and rec['r3_counted_is_family'] and rec['f_weights_are_family'])
    return rec


def qp_check(before: np.ndarray, after: np.ndarray, kc: pd.DataFrame, claws: pd.DataFrame) -> dict:
    """Whether an exchange keeps, within every type and claw number, the multiset of the KCs' weight vectors (claw j
    for claw j), and the share of KCs whose vector changed."""
    k, kc_of = _per_kc(kc, claws)
    rows = pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).to_dict()
    vb = {kid: tuple(np.asarray(before)[rows[kid]]) for kid in k.index}
    va = {kid: tuple(np.asarray(after)[rows[kid]]) for kid in k.index}
    kept = True
    for _, ids in k.groupby([k['kc_type'].astype(str), k['n_claws'].astype(int)]).groups.items():
        if sorted(vb[i] for i in ids) != sorted(va[i] for i in ids):
            kept = False
    share = float(np.mean([vb[i] != va[i] for i in k.index]))
    return dict(kept=bool(kept), changed=bool(share > 0), share_kcs_changed=share)


def identity_path(wiring: str) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def identity_state(wiring: str, lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' (written under the committed lock and not exact: the wiring's reads stop) or 'missing'."""
    rec = _read_json(identity_path(wiring))
    lock = lock if lock is not None else require_lock()
    if not rec or rec.get('lock_sha256') != lock['sha256']:
        return 'missing'
    return 'exact' if rec.get('exact') is True else 'failed'


def identity_waits(wiring: str, lock: Optional[Mapping] = None) -> Optional[str]:
    """Why a wiring's reads must wait (None if they need not; E162's): its identity is not written under the
    committed lock, or is not exact."""
    st = identity_state(wiring, lock)
    if st == 'exact':
        return None
    if st == 'missing':
        return f'part I is not done on {wiring} under the committed lock (no identity_{wiring}.json)'
    return f'the identity on {wiring} is not exact: its reads stop (outcome (z))'


def identity_on(wiring: str, lock: Mapping, panels: Sequence[str] = PANELS) -> dict:
    """Part I on one wiring, written to identity_<wiring>.json: the shapes' identities (`shape_identities`), then F
    through the read's path (`run_read`) on each of `panels` against the family's saved run (0 differing spike counts
    and responses with APL on and off, both holds at factor 1). A check that raises is recorded (exact False)."""
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=lock['sha256'], hold_form=E161.HOLD_FORM, panels={}, errors={}, **_commits())
    try:
        rec['shapes'] = shape_identities(wiring)
    except (RuntimeError, ValueError) as e:
        rec['errors']['shapes'] = str(e)
        rec['shapes'] = dict(exact=False)
    for panel in panels:
        try:
            rr = run_read('F', wiring, panel, label='E164 identity')
        except (RuntimeError, ValueError) as e:
            rec['errors'][panel] = str(e)
            continue
        start, hold = rr['start_run'], rr['hold']
        rp = dict(start_run=start.tag, start_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
                  read_targets=[int(x) for x in rr['read_targets'][:2]], thr_factor=float(hold['thr_factor']),
                  apl_factor=float(hold['apl_factor']), hold_n_sims=int(hold['n_sims']),
                  differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                          for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                  params_equal_start=rr['params'] == rr['start_params'], seconds=rr['seconds'],
                  peak_rss_gb=rr['peak_rss_gb'])
        rp['exact'] = bool(rp['thr_factor'] == 1.0 and rp['apl_factor'] == 1.0
                           and all(v == 0 for v in rp['differ'].values()))
        rec['panels'][panel] = rp
        print(f"E164 identity {wiring} {panel}: exact {rp['exact']}, hold x{rp['thr_factor']:.6g} / "
              f"x{rp['apl_factor']:.6g} in {rp['hold_n_sims']} simulations, {rp['seconds']:.0f} s", flush=True)
        del rr
        gc.collect()
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = bool(not rec['errors'] and rec['shapes'].get('exact') is True
                        and len(rec['panels']) == len(PANELS) and all(r['exact'] for r in rec['panels'].values()))
    _write_json(identity_path(wiring), rec)
    return rec


def part_identity(wirings: Sequence[str] = ('real',)) -> Dict[str, dict]:
    """Part I's identity (`identity_on`) on each of `wirings`, at the committed lock; RuntimeError naming the wirings
    whose identity is not exact (each record written first)."""
    lock = require_lock()
    recs = {w: identity_on(w, lock) for w in wirings}
    bad = [w for w, r in recs.items() if not r['exact']]
    if bad:
        raise RuntimeError(f'the identity is not exact on {bad}: '
                           + json.dumps({w: recs[w]['errors'] for w in bad}, default=_json_default))
    return recs


def ensure_identity(wiring: str, lane: str, lock: Mapping, reclaim: bool = False) -> bool:
    """Runs part I on a wiring for the lane that reaches it first (claimed as 'identity_<wiring>_<the lock's
    sha256[:12]>'; E162's); False if another process holds the claim. The claim is kept once the record is written,
    exact or not, and released if the run fails before."""
    from experiments import E134_population_baseline as B
    tag = f"identity_{wiring}_{lock['sha256'][:12]}"
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        return False
    try:
        rec = identity_on(wiring, lock)
    except BaseException:
        B.release(tag, root=out_dir())
        raise
    if not rec['exact']:
        print(f"E164 the identity on {wiring} is not exact: its reads stop ({rec['errors']})", flush=True)
    return True


# ---------------------------------------------------------------------------
# the lanes

def wirings_of(which: str) -> Tuple[str, ...]:
    """'T', 'S', 'all' or a comma-separated list of wiring labels (E136's)."""
    from experiments import E136_stage_population_fit as F
    named = {'T': F.T_WIRINGS, 'S': F.S_WIRINGS, 'all': F.WIRINGS}
    if which in named:
        return tuple(named[which])
    ws = tuple(which.split(','))
    bad = [w for w in ws if w not in F.WIRINGS]
    if bad:
        raise ValueError(f'unknown wirings {bad}')
    return ws


def planned_reads(arms: Sequence[str], wirings: Sequence[str]) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) in a forward lane's order: per wiring, per arm, the four panels (so that a lane finishes
    the arms of one wiring before the next, whose identity it may have to run)."""
    bad = [a for a in arms if a not in ARMS or a == 'F']
    if bad:
        raise ValueError(f'not arms to read: {bad}')
    return [(a, p, w) for w in wirings for a in arms for p in PANELS]


def lane_plan(jobs: Sequence[Tuple[str, str, str]], done: set, state: Mapping[str, str]
              ) -> Tuple[List[Tuple[str, str, str]], List[str], List[str]]:
    """A lane's next steps (E162's `lane_plan`): (the jobs to read now, whose wiring's identity is exact; the wirings
    whose identity is missing, in the order their first job comes; the wirings whose identity failed)."""
    now, missing, failed = [], [], []
    for a, p, w in jobs:
        if read_tag(a, p, w) in done:
            continue
        st = state[w]
        if st == 'exact':
            now.append((a, p, w))
        elif st == 'missing':
            if w not in missing:
                missing.append(w)
        elif w not in failed:
            failed.append(w)
    return now, missing, failed


def part_read(lane: str, arms: Sequence[str], wirings: Sequence[str], reverse: bool = False,
              reclaim: bool = False, wait_s: float = 300.0) -> None:
    """A lane of reads (`planned_reads`, reversed with `reverse`), skipping what is done or claimed elsewhere. As
    E162's lanes: a missing identity of a wiring is run by the lane itself before that wiring's reads
    (`ensure_identity`), a wiring whose identity is not exact is not read, and while another process runs a wiring's
    identity the lane reads the others, then waits `wait_s` and passes again. Refuses before the committed lock and
    predictions."""
    lock = require_lock()
    require_predictions()
    jobs = planned_reads(arms, wirings)
    jobs = jobs[::-1] if reverse else jobs
    ws = list(dict.fromkeys(w for *_, w in jobs))
    told = set()
    while True:
        waiting = False
        for job in jobs:
            done = set(reads_table().tag)
            state = {w: identity_state(w, lock) for w in ws}
            now, missing, failed = lane_plan([job], done, state)
            for w in failed:
                if w not in told:
                    print(f'E164 lane {lane}: {identity_waits(w, lock)}', flush=True)
                    told.add(w)
            if missing:
                if not ensure_identity(missing[0], lane, lock, reclaim):
                    waiting = True
                    continue
                state[missing[0]] = identity_state(missing[0], lock)
                now, _, _ = lane_plan([job], done, state)
            for a, p, w in now:
                read(a, w, p, lane, reclaim, done)
        if not waiting:
            return
        print(f'E164 lane {lane}: waiting {wait_s:.0f} s for an identity another process runs', flush=True)
        time.sleep(wait_s)


# ---------------------------------------------------------------------------
# part A (no simulation)

def _reading_responses(run, wiring: str, second: bool = False) -> pd.DataFrame:
    """A run's KC somata at megamat by E160's reading of record (`values_at`; with `second`, two or more spikes):
    KCs (kc_id) x the reading's odors, 1 / 0."""
    from experiments import E160_coresponders as E160
    if second:
        v = E160.read_reading(run, CO_READING, wiring, E160.SECOND_READING)
    else:
        v = E160.values_at(run, CO_READING, wiring)
    r = v.responds.astype(float)
    r.index = pd.Index(np.asarray(r.index.get_level_values('kc_id')), name='kc_id')
    return r


def claw_drive(run, odors: Sequence[str], claws: pd.DataFrame, condition: str = 'on') -> np.ndarray:
    """A run's claw drive (claws x `odors`, the claws' order): E160's (kcq.stage_readings' `stage_changes` at the
    claws: the window mean minus the settled pre-odor mean, spike share 0), its positive part, under `condition` ('on'
    E160's; 'off' the drive before any inhibition). RuntimeError if the run's claws are not `claws`' (the same KCs in
    the same order)."""
    from kcq import stage_readings as R
    kc_of = np.asarray(run.meta['kc_of_claw'])
    if not np.array_equal(kc_of.astype(str), claws['kc_id'].to_numpy().astype(str)):
        raise RuntimeError(f"{run.tag}: the run's claws are not the counts' claws")
    X = R.stage_changes(run, 'kc_claw', condition, list(odors))
    if len(X) != len(kc_of):
        raise RuntimeError(f'{run.tag}: {len(X)} claws in the stage, {len(kc_of)} in the meta')
    return np.clip(X.to_numpy(dtype=float), 0.0, None)


def strongest_claw_counts(run, responds: pd.DataFrame, claws: pd.DataFrame, condition: str = 'on') -> dict:
    """How often the most strongly driven claw of a response (KC and odor with a response in `responds`) has no
    counted synapse: the claw with the largest drive (`claw_drive` under `condition`) among the KC's claws; beside, the
    share of all claws and of the responding KCs' claws with no counted synapse."""
    odors = list(responds.columns)
    D = claw_drive(run, odors, claws, condition)
    kc_of = claws['kc_id'].to_numpy()
    zero = claws['kept'].to_numpy(dtype=float) == 0
    rows = pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).to_dict()
    R_ = responds.to_numpy(dtype=float)
    ids = list(responds.index)
    n_resp, n_zero, kcs_resp = 0, 0, set()
    for i, kid in enumerate(ids):
        idx = rows.get(kid)
        if idx is None:
            continue
        for j in range(len(odors)):
            if R_[i, j] > 0.5:
                d = D[idx, j]
                if d.max() <= 0:
                    continue
                n_resp += 1
                n_zero += int(zero[idx[int(np.argmax(d))]])
                kcs_resp.add(kid)
    resp_claws = [c for kid in kcs_resp for c in rows[kid]]
    return dict(condition=condition, n_responses=n_resp,
                strongest_claw_zero=n_zero / n_resp if n_resp else np.nan,
                claws_zero_share=float(zero.mean()),
                responding_kcs_claws_zero_share=float(zero[resp_claws].mean()) if resp_claws else np.nan)


def part_a(wirings: Optional[Sequence[str]] = None, write_predictions: bool = True) -> dict:
    """Part A, no simulation, on the eight wirings (or `wirings`), from the family's saved megamat runs (E161's
    `start_point`: E134's megamat_held) and the counts:
    - part_a_shapes.csv: per wiring and arm, `shape_stats` of its APL->KC shape before the breadth factor (R3: its
      KC->APL shape; QP the exchanged normalized weights), and after the family's breadth factor beside;
    - part_a_fifths.csv: per wiring and reading (E160's of record and two or more spikes), the shares of the KCs,
      responses and co-responses by fifth of the counted amount for the claw number (`counted_fifths`, E160's
      `class_shares`), with each arm's mean amount per KC in each fifth relative to the mean over KCs (after the breadth
      factor);
    - part_a_strongest_claw.csv: per wiring, `strongest_claw_counts` at the reading of record, the drive with APL on
      (E160's) and with APL off;
    - part_a_predictions.csv and the predictions (`predict`): per wiring, reading and arm, `coresponse_shift` of its
      weight on the driven claws (`effective_amount`, breadth factor included; 'shift', the prediction's) and of its
      per-KC amount ('shift_amount', beside), each against the family's.
    Writes part_a.json (the means over the wirings) and, with `write_predictions`, experiments/E164_predictions.json and
    results/.../predictions.json with the same bytes (refused once a read exists under the committed lock)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    t0 = time.time()
    ws = tuple(wirings or F.WIRINGS)
    arms = [a for a in ARMS if a not in ('F', 'D1L')]
    shapes, fifths, strongest, preds = [], [], [], []
    for w in ws:
        kc, claws = count_tables(w)
        k, kc_of = _per_kc(kc, claws)
        Pp = E83.wiring_parts(w)
        breadth = Pp['breadth'].astype(float)
        fifth = counted_fifths(kc, claws)
        _, run = start_point(w, 'megamat')
        resp = {'record': _reading_responses(run, w), 'raw': _reading_responses(run, w, second=True)}
        driven = claw_drive(run, list(resp['record'].columns), claws, 'off') > 0
        amounts, effective = {}, {}
        for a in ['F'] + arms:
            wa0, wk = base_weights(a, w)
            x = (wk if ARMS[a].kcapl != 'family' else wa0).to_numpy(dtype=float)
            shapes.append(dict(wiring=w, arm=a, direction='KC>APL' if ARMS[a].kcapl != 'family' else 'APL>KC',
                               weighting='before_breadth', **shape_stats(x, kc, claws)))
            wa = E161.weighted(wa0, breadth, FAMILY_EXP)
            shapes.append(dict(wiring=w, arm=a, direction='APL>KC', weighting='after_breadth',
                               **shape_stats(wa.to_numpy(dtype=float), kc, claws)))
            amounts[a] = wa.groupby(level=H.KC_ID_LEVEL, sort=False).sum().reindex(k.index)
            effective[a] = effective_amount(wa.to_numpy(dtype=float), driven, kc_of, k.index)
        for rd, r in resp.items():
            n_odors = r.sum(axis=1).reindex(k.index)
            sh = E160.class_shares(fifth.astype(str), n_odors)
            for a, amt in amounts.items():
                u = amt / amt.mean()
                m = u.groupby(fifth.astype(str)).mean()
                sh[f'amount_{a}'] = m.reindex(sh['value']).to_numpy()
            for row in sh.to_dict(orient='records'):
                fifths.append(dict(wiring=w, reading=rd, **row))
            base = coresponse_shift(effective['F'], n_odors)
            base_a = coresponse_shift(amounts['F'], n_odors)
            for a in amounts:
                s = coresponse_shift(effective[a], n_odors)
                sa = coresponse_shift(amounts[a], n_odors)
                preds.append(dict(wiring=w, reading=rd, arm=a, co=s['co'], resp=s['resp'], index=s['index'],
                                  shift=s['index'] / base['index'] - 1.0, index_amount=sa['index'],
                                  shift_amount=sa['index'] / base_a['index'] - 1.0))
        for c in ('on', 'off'):
            strongest.append(dict(wiring=w, reading='record', **strongest_claw_counts(run, resp['record'], claws, c)))
        print(f'E164 part A {w}: {time.time() - t0:.0f} s', flush=True)
    d = out_dir()
    tabs = dict(shapes=pd.DataFrame(shapes), fifths=pd.DataFrame(fifths), strongest_claw=pd.DataFrame(strongest),
                predictions=pd.DataFrame(preds))
    for name, df in tabs.items():
        df.to_csv(d / f'part_a_{name}.csv', index=False)
    summary = part_a_summary(tabs)
    _write_json(d / 'part_a.json', dict(summary, wirings=list(ws), host=_host(), time=_now(),
                                        seconds=round(time.time() - t0, 1), **_commits()))
    if write_predictions:
        write_predictions_file(predict(tabs['predictions']), summary)
    return summary


def part_a_summary(tabs: Mapping[str, pd.DataFrame]) -> dict:
    """Part A's means over the wirings: the shapes (before and after the breadth factor), the shares by fifth at both
    readings, the strongest claw's counts and the co-response shifts."""
    sh = tabs['shapes']
    num = [c for c in sh.columns if c not in ('wiring', 'arm', 'direction', 'weighting')]
    shapes = {f'{a}/{wt}': {c: float(g[c].mean()) for c in num}
              for (a, wt), g in sh.groupby(['arm', 'weighting'], sort=False)}
    fi = tabs['fifths']
    cols = [c for c in fi.columns if c not in ('wiring', 'reading', 'value')]
    fifths = {rd: {str(v): {c: float(g[c].mean()) for c in cols} for v, g in x.groupby('value')}
              for rd, x in fi.groupby('reading')}
    st = tabs['strongest_claw']
    strongest = {c: {k: float(g[k].mean()) for k in g.columns if k not in ('wiring', 'reading', 'condition')}
                 for c, g in st.groupby('condition')}
    pr = tabs['predictions']
    shifts = {rd: {a: dict(mean=float(g['shift'].mean()), min=float(g['shift'].min()), max=float(g['shift'].max()),
                           n_positive=int((g['shift'] > 0).sum()), n_wirings=int(len(g)),
                           mean_amount=float(g['shift_amount'].mean()) if 'shift_amount' in g else np.nan)
                   for a, g in x.groupby('arm', sort=False)} for rd, x in pr.groupby('reading')}
    return dict(shapes=shapes, fifths=fifths, strongest_claw=strongest, shifts=shifts)


PREDICTION_RULE = (
    "Part A's prediction of an arm's direction on the co-response at megamat's somata (the reading of record), from the "
    "family's saved megamat runs on the eight wirings, before any read. Each claw is clipped at zero after APL's "
    "inhibition (olfsysm's default), so APL's weight inhibits a KC at an odor only on the claws the odor drives. Per KC, "
    "the arm's APL->KC weight (the family's breadth factor at exponent 2 included) summed over the claws with a positive "
    "drive with APL off at an odor, averaged over the reading's odors, relative to the mean over KCs; its mean weighted "
    "by each KC's co-responses in the family's run (k (k - 1) / 2 at k odors) over its mean weighted by the KC's "
    "responses (k) is the arm's co-response index; the shift is the arm's index over the family's minus 1, averaged "
    "over the eight wirings. The hold keeps the number of responses, so inhibition moved onto the co-responders "
    "relative to the responders should lower the co-response: a mean shift of "
    f"+{PREDICTION_MIN_SHIFT:g} or more predicts 'falls (toward the flies)', of -{PREDICTION_MIN_SHIFT:g} or less "
    "'rises (away from the flies)', otherwise 'no clear direction'. The same index of the per-KC amount (all claws) is "
    "given beside. It is a first-order reading of who is inhibited with the family's responders and drive held fixed; "
    "it is not a model run.")
PREDICTION_FIXED: Dict[str, str] = {
    'R3': ("no clear direction: R3 changes only the KC->APL weights; with one APL they change how strongly each odor "
           "drives APL, not which KCs it inhibits, so the co-response index of its APL->KC weights is the family's"),
    'D1L': ("falls (toward the flies), as E161's D1 did at megamat's somata (the family 2.85, D1 2.64, the flies 1.93; "
            "co-response, lower is nearer the flies), if the move is not the panel's own odors'; part L's class reads "
            "whether it stays"),
}


def predict(pred: pd.DataFrame) -> Dict[str, dict]:
    """Each arm's predicted direction on the co-response (PREDICTION_RULE) from part A's per-wiring shifts at the
    reading of record, the raw reading's beside; R3 and D1L by PREDICTION_FIXED."""
    out = {}
    rec = pred[pred.reading == 'record']
    raw = pred[pred.reading == 'raw']
    for a in ARMS:
        if a == 'F':
            continue
        g, g2 = rec[rec.arm == a], raw[raw.arm == a]
        m = float(g['shift'].mean()) if len(g) else np.nan
        d = dict(mean_shift=m, shifts={str(r.wiring): float(r.shift) for r in g.itertuples()},
                 n_wirings_positive=int((g['shift'] > 0).sum()), n_wirings=int(len(g)),
                 mean_shift_raw=float(g2['shift'].mean()) if len(g2) else np.nan,
                 mean_shift_amount=float(g['shift_amount'].mean()) if 'shift_amount' in g and len(g) else np.nan,
                 direction=predict_direction(m), rule='part A')
        if a in PREDICTION_FIXED:
            d.update(direction=PREDICTION_FIXED[a].split(':')[0].split(',')[0], why=PREDICTION_FIXED[a],
                     rule='fixed beforehand')
        out[a] = d
    return out


def write_predictions_file(preds: Mapping[str, dict], summary: Mapping) -> dict:
    """The predictions written to experiments/E164_predictions.json and results/.../predictions.json with the same
    bytes, with the rule, part A's means and the lock's sha256; refused once a read exists under the committed lock
    (they are written before any read)."""
    lock = require_lock()
    rt = reads_table()
    if len(rt) and 'lock_sha256' in rt.columns and (rt.lock_sha256.astype(str) == lock['sha256']).any():
        raise PermissionError('reads exist under the committed lock: the predictions are not rewritten')
    rec = json.loads(json.dumps(dict(
        experiment=EXPERIMENT, rule=PREDICTION_RULE, min_shift=PREDICTION_MIN_SHIFT, predictions=dict(preds),
        part_a=dict(shifts=summary['shifts'], strongest_claw=summary['strongest_claw'],
                    fifths_record={v: {c: x[c] for c in ('share_kcs', 'share_responses', 'share_coresponses')}
                                   for v, x in summary['fifths'].get('record', {}).items()}),
        entry_chances=ENTRY_CHANCES, lock_sha256=lock['sha256'], host=_host(), time=_now(), commits=_commits()),
        default=_json_default))
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    PREDICTIONS_COPY.write_text(txt)
    dst = out_dir() / PREDICTIONS_NAME
    tmp = dst.with_name(f'.{PREDICTIONS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, dst)
    return rec


def require_predictions(check_git: bool = True) -> dict:
    """The committed predictions: experiments/E164_predictions.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../predictions.json, of the committed lock; PermissionError otherwise.
    Its sha256 (of the file) in 'sha256'. No read runs without it."""
    from kcq import stage_readings as R
    if not PREDICTIONS_COPY.exists():
        raise PermissionError(f'{PREDICTIONS_COPY.name}: no predictions yet (--part a, then commit it)')
    if check_git and not R._committed(PREDICTIONS_COPY):
        raise PermissionError(f'{PREDICTIONS_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / PREDICTIONS_NAME
    if not shared.exists() or shared.read_bytes() != PREDICTIONS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from {PREDICTIONS_COPY.name}')
    rec = json.loads(PREDICTIONS_COPY.read_text())
    if rec.get('lock_sha256') != require_lock(check_git)['sha256']:
        raise PermissionError('the predictions are of another lock')
    rec['sha256'] = _sha256_file(PREDICTIONS_COPY)
    return rec


# ---------------------------------------------------------------------------
# the lock

CLASSES: Dict[str, str] = {
    'on_the_gate': ("as scored in E139 (E136's classify against the family on the same wirings and flies; megamat "
                    "against all its flies, the bar megamat's spreads against E136's held-out half, the all-flies "
                    "spreads beside, a class that differs a near-tie); a variant outside a realism band keeps no class"),
    'moves_toward_the_flies': ("as in E161 as ruled: |error| of the co-response (E160's one-fly units, reading of "
                               "record) at megamat's somata falls by more than the family's spread over its eight "
                               "wirings on six of the eight; a wiring with a failed hold counts as not fallen; matched "
                               "response rates beside"),
    'at_the_flies': "as in E161: the arm's mean |error| inside the most atypical fly's",
    'free_on_the_gate': ("as in E161: moves the co-response toward the flies at megamat's and validation2's baseline "
                         "somata, with no worsening of the megamat stage error, of a stage or of a held-out panel "
                         "beyond the spread; never with a failed hold"),
    'amounts_or_placement': ("'the amounts'' where Q3 moves the co-response, Q2 moves it and Q1 does not; 'the "
                             "placement's' the reverse; otherwise 'both together' (OPEN_POINTS 7)"),
    'weight_or_assignment': ("'the weight's': Q3 moves it, and both QP draws stay within the family's spread at "
                             "megamat's somata; 'the assignment's': a QP draw lies beyond the spread, in either "
                             "direction (OPEN_POINTS 8)"),
    'counted_anatomy': "'the counted anatomy does it': X1 or X2 moves the co-response toward the flies",
    'part_l': ("'the move stays': D1L moves the co-response toward the flies at megamat's or at validation2's baseline "
               "somata by the class, where D1 did (E161's classes.json); otherwise 'the panel's own odors''"),
    'part_v': ("'found again': the change has the six flies' sign and exceeds the set's spread over the family's "
               "wirings, in both sets; 'the six's alone': in neither (atlas's experiments/E164_part_v.py)"),
}
OUTCOMES: Dict[str, str] = {
    'rule': ("the first of (z), (a), (b), (c), (d) that applies, over Q1, Q2, Q3, X1, X2 and R3; (e) to (i) go beside; "
             "QP1 and QP2 are controls, classed and tabled with (f); D1L is part L's (h)"),
    'z': ('An identity fails, or the rates cannot be held on half of the wirings (1 in 20). The arms concerned stop. '
          '(z) is the experiment\'s letter only where an identity fails or every letter arm stops (E161).'),
    'a': ("An arm holds (1 in 12). It goes to Tom and Yang as a candidate, is read as a population of model flies, and "
          "is confirmed on the co-response at validation2's sets i and j and at the control mixtures, once."),
    'b': ("No arm holds, and one is free on the gate (1 in 6). The co-responders are in part the KCs that the counted "
          "claw synapses leave under-inhibited. It goes to Tom and Yang, with the case for reading the co-response as "
          "a guard. It becomes no base here."),
    'c': ('Arms move the co-response only at a cost on the gate (1 in 3). With E161 and E163 this is the third trade, '
          'for a mechanism that touches neither the drive nor the runs with APL off. The trade is then the model\'s '
          'own, and it is tabled beside theirs.'),
    'd': ('No arm moves the co-response toward the flies (1 in 3). The KCs with little counted APL respond together '
          'for another reason. An arm that moves it away says that the unequal amounts hold the family\'s co-response '
          'down.'),
    'e': "the amounts' or the placement's", 'f': "the weight's or the assignment's",
    'g': 'whether the counted anatomy does it', 'h': 'part L', 'i': 'part V',
}
ENTRY_CHANCES: Dict[str, str] = {
    'z': '1 in 20', 'a': '1 in 12', 'b': '1 in 6', 'c': '1 in 3', 'd': '1 in 3',
    'megamat_stage_error': ("on strength by odor the unrefitted family reads 0.918 on its eight wirings against all the "
                            "flies (one-fly units, lower is better), bar 0.020; most arms within the bar; about 1 in 12 "
                            "that an arm holds"),
    'coresponse': ("the family 2.85 at megamat's somata, the flies 1.93 (absolute error 5.46 one-fly units, spread "
                   "0.64); the planner's probe: 0.34 of the co-responses in the fifth with the least counted APL for "
                   "the claw number, 0.12 in the fifth with the most; a fall of 0.1 to 0.2 if evened amounts spread "
                   "the responses; about 1 in 2 that an arm moves it toward the flies, 1 in 6 at no cost on the gate"),
}
# the places where the entry is silent and this code chose (numbered; for viki's planner before any arm is read)
OPEN_POINTS: Tuple[str, ...] = (
    "1. The counts: c_kj is pyolfsysm's per-claw kept count of APL>KC synapses on the family's claws (E10's "
    "aplkc_flat_counts; a (KC, claw) with several rows of the wiring has its count split evenly over them, as the "
    "loader does), and the family's normalized APL->KC weights are these times one constant on every wiring (checked "
    "in part I). a_k is the counts' no_claw (calyx synapses on no claw of the wiring, including claw ID -1 where the "
    "wiring has no claw -1 for the KC) and p_k the peduncle's; the calyx synapses on a claw the wiring does not have "
    "(dropped_claw, 2587 on the hemibrain) are in neither, as in E96's and E99's X forms (T2, T1).",
    "2. The same counts and groups on all eight wirings: the re-drawn wirings keep every claw's row (KC, claw, type) "
    "and change its bouton, so c_kj, a_k, p_k, the groups and Q1 to Q3, X1, X2 and R3 are the hemibrain's on every "
    "wiring; only the breadth factor (the family's breadth on that wiring) and QP's draws differ.",
    "3. Q2 for a KC in a pooled group (a group under 20 KCs pooled with the next lower claw count): its amount is n_k "
    "m_G (the group's mean per claw times its own claws), not the group's mean amount per KC, so that Q1 * Q2 / Q3 is "
    "the counted weights claw by claw and Q2 and Q3 keep every group's total. In unpooled groups the two are the same.",
    "4. 'Q1's and Q2's shapes multiply to the counted weights claw by claw' (part I) is read as Q1 * Q2 / Q3 = the "
    "counted shape (all four scaled to a mean of 1, which they share): Q1 carries the amount and Q2 the placement, each "
    "with the group's level m_G = Q3 once. Checked within 1e-12, with Q1, Q2 and Q3 keeping every group's total and "
    "X1's and X2's sums per KC the counts'.",
    "5. The scale: an arm's shape (mean 1 over the claws) times the mean of the family's normalized weights (1 to "
    "rounding) takes their place, then the family's breadth factor; F and QP use the normalized weights' own values, so "
    "F is the family exactly and QP's amounts are the family's. The hold's one factor on the tied APL scales absorbs "
    "any change of the overall amount. R3's KC->APL weights are Q3's form of the KC>APL counts, scaled likewise; its "
    "groups are E99's on the same claw numbers.",
    "6. QP: KC k takes the weights of KC p(k), claw j for claw j in the wiring's order of a KC's claws, p a permutation "
    "within each (type, claw number) group (groups in sorted order), seeds [164, draw, E136's seed index of the "
    "wiring], one permutation per wiring for all four panels, as E161's KP. The exchange is of the normalized weights "
    "before the breadth factor; each KC keeps its own breadth factor.",
    "7. 'Moves the co-response' in the classes (e), (f) and (g) is E161's 'moves the co-response toward the flies' at "
    "megamat's somata by the reading of record, on the eight wirings; an arm read on T only (not sent to part S) does "
    "not move it. Where Q3 does not move it, (e) is 'Q3 does not move it' (the entry gives 'both together' only as the "
    "alternative to the two named classes). The same at matched response rates beside, a differing class a near-tie.",
    "8. (f): 'beyond the spread' for a QP draw is the mean change of |error| at megamat's somata over the wirings it is "
    "read on (T, or all eight) beyond the family's spread, either direction. 'The assignment's' is given whenever a "
    "draw is beyond, whatever Q3 does; 'the weight's' needs Q3 to move it and both draws within; otherwise 'neither'.",
    "9. D1L: E161's D1 (power 0.5 on the drive, E161's drive tables over the 55 stimuli on hand, which this experiment "
    "reads from E161's results) with E161's DL leave-out: the read panel's odors by abbreviation at any concentration, "
    "and a mixture with a single odor of its session among them (E161's rulings, point 4). Its breadth is taken again "
    "under the factor over the APL16 input, as DL's (E161's rulings, point 6), cached in this experiment's prepass/. "
    "Read on all eight wirings at once (the entry's 32 reads), with no part S of its own. E161's DL was D2, so D1L is "
    "new, not a re-read of DL.",
    "10. Part L's class: 'the move stays' if D1L moves the co-response toward the flies at a reading (megamat's "
    "somata or validation2's baseline somata) where E161's D1 did (D1 did at both, on all eight wirings, by E161's "
    "classes.json); 'the panel's own odors'' otherwise.",
    "11. Part I on all four panels (the entry names megamat and APL16), as E161's and E163's were ruled; on the "
    "hemibrain first, and on each other wiring by the lane that reaches it first (E162's ensure_identity); a wiring "
    "whose identity is not exact is not read.",
    "12. Part A's fifths: each KC's counted amount per claw over its group's mean per claw, (c_k / n_k) / m_G, ranked "
    "over all KCs into fifths with ties broken in the KCs' order (E99's _rank_fifths); the KCs with no counted synapse "
    "(2.3 % of the KCs on the hemibrain) all fall in the first fifth, ordered among themselves by the table's order. "
    "Responses and co-responses by E160's reading of record (one KC at k odors gives k (k - 1) / 2 co-responses, "
    "E160's class_shares) and with two or more spikes beside.",
    "13. Part A's strongest claw: per response at megamat's somata by the reading of record, the claw of the KC with "
    "the largest positive drive (E160's claw drive: the claw stage's window mean minus the settled pre-odor mean, APL "
    "on); responses with no positive claw drive are left out. The same with the drive with APL off (before any "
    "inhibition) beside, since with APL on a claw with counted synapses is the one inhibited.",
    "14. Part A's predictions: the rule in PREDICTION_RULE (the co-response index of each arm's APL->KC weight on the "
    "claws each odor drives with APL off, breadth factor included, on the family's responders; a shift of 0.02 or more "
    "names a direction). The weight on the driven claws and not the KC's whole amount, because each claw is clipped at "
    "zero after inhibition, so Q1 (which keeps every KC's amount) would otherwise be predicted to change nothing. R3 "
    "and D1L are predicted by reasoning (PREDICTION_FIXED), not by the index.",
    "15. Part S's list as E161's: an arm of part E whose megamat stage error or co-response (|error| at any exploring "
    "reading) moved, as a mean over T, beyond the family's spread, and that is held (its holds fail on fewer than two "
    "T wirings); the letter waits while any is not read on S.",
    "16. Part V for an arm here: one whose validation2 change (strength by odor, APL on, the arm's wirings) lies beyond "
    "the family's spread there, through atlas's part_v(arms, arm_run=E164's loader, source='E164'), its six's sign from "
    "this experiment's score_panels.csv (E136's score_panels: panel 'validation2', views 'strength', condition 'on', "
    "columns wiring, arm, view_strength); 'waiting on part V' until atlas's six_change reads that source.",
    "17. The APL-off check: Q1 to X2, R3 and QP change only weights to or from APL, so their APL-off runs must be the "
    "family's (the hold's threshold factor 1 and 0 differing APL-off counts, E161's point 3); an arm that fails it gets "
    "no class and goes to a planner. D1L, with a threshold factor, is not checked so.",
    "18. The realism for every arm: the bands through E136's classify (APL16 rows), and in the reads' rows the APL "
    "scales after the hold, the CV over KCs of the summed weights to and from APL (after and before the breadth "
    "factor), the shares of claws and KCs at zero APL->KC weight, the largest spike counts and the response rates by "
    "KC type.",
)


def lock_contents() -> dict:
    """The definitions the lock fixes (`write_lock`): the arms, the counts' totals and groups on the hemibrain, each
    shape's sha256 and statistics, D1L's leave-out per panel, the hold and start (E161's), the classes, outcomes,
    chances and OPEN_POINTS, with E160's, E161's and E134's locks' sha256."""
    from experiments import E160_coresponders as E160
    E161 = _e161()
    kc, claws = count_tables('real')
    k, kc_of = _per_kc(kc, claws)
    kc2, claws2 = count_tables('real', 'KC>APL')
    groups = k.groupby('group').agg(n_kcs=('n_claws', 'size'), c=('c', 'sum'), claws=('n_claws', 'sum'))
    groups['claw_numbers'] = k.groupby('group')['n_claws'].agg(lambda x: ' '.join(map(str, sorted(set(x)))))
    groups['m_G'] = groups['c'] / groups['claws']
    st = E161.on_hand()[1]
    left = {p: [x for x in st.key if x not in set(E161.kept_stimuli(st, E161.panel_abbrevs(p)))] for p in PANELS}
    shapes = {s: dict(sha256=_sha(aplkc_shape(s, kc, claws)), **shape_stats(aplkc_shape(s, kc, claws), kc, claws))
              for s in SHAPES}
    shapes['R3_kcapl'] = dict(sha256=_sha(aplkc_shape('Q3', kc2, claws2)),
                              **shape_stats(aplkc_shape('Q3', kc2, claws2), kc2, claws2))
    e161_lock = E161.LOCK_PATH
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        family="C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83)",
        wirings=dict(S=['real', 'P1', 'P2', 'M1'], T=['P3', 'P4', 'M2', 'M3']),
        panels=list(PANELS), arms={a: asdict(s) for a, s in ARMS.items()},
        part_arms={k_: list(v) for k_, v in PART_ARMS.items()}, letter_arms=list(LETTER_ARMS),
        control_arms=list(CONTROL_ARMS),
        counts=dict(source=("pyolfsysm's connectome_APL_KC_synapse_counts on the family's claws (E10's "
                            "aplkc_flat_counts for APL>KC), Pratyush's hemibrain"),
                    totals_aplkc={c: float(kc[c].sum()) for c in kc.columns if c not in ('kc_id', 'kc_type', 'group')},
                    totals_kcapl={c: float(kc2[c].sum()) for c in kc2.columns if c not in ('kc_id', 'kc_type',
                                                                                          'group')},
                    group_min=GROUP_MIN, groups=json.loads(groups.reset_index().to_json(orient='records')),
                    claws_sha256=_sha(claws['kept'].to_numpy()), kcapl_claws_sha256=_sha(claws2['kept'].to_numpy())),
        shapes=shapes,
        weights=("an arm's per-claw shape (mean 1) times the mean of the family's normalized APL->KC weights in their "
                 "place, then the family's breadth factor at exponent 2 (E161's weighted; the family's breadth over "
                 "the APL16 input; D1L's taken again under its threshold factor); KC->APL the family's normalized "
                 "weights, R3's Q3's form of the KC>APL counts; set in place on the built simulator (E161's build_arm)"),
        qp=dict(seed=QP_SEED, draws=QP_DRAWS, groups='KC type and number of claws',
                seeds='[QP_SEED, draw, E136 seed_index(wiring)]'),
        d1l=dict(power=D1L_POWER, from_e161=("D1's drive (E161's kc_drive over the stimuli kept; E161's drive tables) "
                                             "and pre-pass (E161's prepass_breadth, cached here); DL's leave-out"),
                 left_out=left),
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF, hold_tol=0.005,
                  note="E161's as ruled (point 1): E139's hold; 'cannot hold a response rate' is E139's rule"),
        start=("E161's start_point (the family's saved run on the panel and wiring), held at that run's own response "
               "counts with APL on and off (E161's family_counts; E136's read_targets recorded beside)"),
        readings="E134's lock for every stage; the score E136's score_megamat and score_panels under E139's measure",
        coresponse=dict(hook="E161's coresponse (E160's run_coresponse and part-M path)",
                        readings=list(E161.CO_READINGS), moves_on=E161.CO_MOVES_ON,
                        e160_lock_sha256=_sha256_file(E160.LOCK_COPY)),
        part_a=dict(fifths=OPEN_POINTS[11], strongest_claw=OPEN_POINTS[12], prediction_rule=PREDICTION_RULE,
                    prediction_fixed=PREDICTION_FIXED, min_shift=PREDICTION_MIN_SHIFT),
        part_v=dict(module='experiments/E164_part_v.py (atlas)', reading=OPEN_POINTS[15]),
        classes=CLASSES, outcomes=OUTCOMES, chances=ENTRY_CHANCES, open_points=list(OPEN_POINTS),
        e161=dict(lock_sha256=_sha256_file(e161_lock), rulings_note='notes/E161_rulings.md',
                  rulings_record_sha256=(_sha256_file(E161.SCORE_RULINGS_COPY) if E161.SCORE_RULINGS_COPY.exists()
                                         else None)),
        realism=("reported, not optimized: the four bands for every arm and wiring (any flag posted as 'Realism "
                 "flag:'); named hard to defend in advance: Q1 to Q3 rearrange counted synapses (not anatomy), X1 and "
                 "X2 put synapses of the dendrite and the peduncle on the claws; the family's 0.70 of APL's inhibition "
                 "at the PN boutons stays (the connectome's 0.105); " + OPEN_POINTS[17][4:]),
        must_not=("not a fit and not a search: no form beyond those named is read; no measure, gate, yardstick or class "
                  "of record changes; no arm becomes a base; no KC recording enters a weight; no dose of the inhibition "
                  "among KCs changes and the bouton path stays the family's; E161's lock, archive and classes are not "
                  "rewritten"),
        time=_now(), host=_host())


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E164_lock.json and results/.../lock.json with the
    same bytes; commit the first before any read."""
    rec = lock_contents()
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E164_lock.json committed with no uncommitted change (unless not `check_git`)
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
# the score (part S)

RULINGS_COPY = H.HERE / 'experiments' / 'E164_rulings.json'
RULINGS_NAME = 'rulings.json'
RULINGS_NOTES: Tuple[str, ...] = ('notes/E164_rulings.md', 'notes/E164_rulings_edits.md')
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 10:08'
RULINGS: Dict[str, object] = dict(
    source=("notes/E164_rulings.md, 'Before any arm was read: the lock's open points' (planned by " + RULINGS_PLANNER
            + ", posted by viki 2026-12-04 10:23, before any arm was read), and its Section 5 edits, "
              "notes/E164_rulings_edits.md (applied verbatim by viki), applied by hal's Opus code subagent"),
    lock=("the lock stands byte for byte (sha256 011163a7...), the predictions and the hemibrain's identity with it; "
          "where a ruling corrects a line of the lock (points 1 and 10) or adds to it (the draws on S, the tables beside, "
          "the near-ties, part L at matched response rates), the ruling is of record"),
    points={
        **{str(i): 'accepted as locked' for i in (2, 4, 5, 11, 12, 13, 14, 16, 18)},
        '1': ("accepted: c_kj the loader's kept count, a_k the calyx's synapses on no claw, p_k the peduncle's (E96's "
              "counts; X1 and X2 E99's T2 and T1); the synapses on claws the wiring lacks are in no arm and number 2,816 "
              "for APL->KC (E96; the lock's 2,587 is the KC->APL count); X1 holds 22,042 of the calyx's 24,858 APL->KC "
              "synapses (88.7 %), not all"),
        '3': ("accepted: Q2 in a pooled group n_k m_G (only under it does the entry's identity hold and are Q2's amounts "
              "Q3's); it concerns the 45 KCs of the one pooled group (11 and 12 claws)"),
        '6': ("accepted: a KC's vector of counted claw weights moves as a whole, the breadth factor stays with its KC "
              "(E160's ruling 10); one permutation per wiring for all four panels, as E161's KP"),
        '7': ("accepted: E161's class at megamat's somata on eight wirings, matched response rates beside; a T-only arm "
              "has no move for the letter and for (e) to (g) alike; 'Q3 does not move it' labels the case the entry "
              "leaves open, with Q1's and Q2's moves tabled"),
        '8': ("accepted: a draw beyond is its mean change of |error| at megamat's somata over the wirings read, beyond "
              "the family's spread (0.637), either way; the three classes' order as locked; near-ties and two tables "
              "added (below)"),
        '9': ("accepted: D1L by E161's points 4 and 6 (D1's power, DL's leave-out with the mixtures, the breadth taken "
              "again over the APL16 input); all eight wirings, no part S"),
        '10': ("made precise: D1 moved the co-response on 6 of 8 wirings at megamat's somata and on 7 at validation2's "
               "baseline somata, at matched response rates on 5 and 7 (at validation2 only); part L's class is given "
               "again at matched response rates against D1's there, a differing class a near-tie (rule 5)"),
        '15': ("accepted: part S's list as E161's and E163's, any exploring reading; the APL16 panel with APL on has a "
               "narrow spread (0.050) and may send most arms to S"),
        '17': ("accepted: APL off as E161's ruling of 16:50; a failure is the builder's: no class, not counted for the "
               "letter, not (z), and a planner is asked"),
    },
    f_and_the_controls=dict(
        f="(f) reads as written, with point 8's thresholds; no class or threshold is added to it",
        predictions=("the committed predictions stand and are scored as committed, each arm's shift beside the draws'; "
                     "part A's shift for the draws is the index's own (it holds the family's responders fixed, which "
                     "are by selection KCs with small weights)"),
        draws_on_s="QP1 and QP2 go to part S whatever T shows, while held and not yet read on all eight wirings",
        beside=("each arm's mean change minus the draws' on the same wirings ('not told apart' within the spread), "
                "with (e), (f) and (g); each arm's and draw's change on the hemibrain against the seven re-drawn "
                "wirings by E160's ruling 8, a lead (rule 4)"),
        near_ties=("'the weight's' where Q3's mean change is not beyond the two draws' mean by more than the spread; "
                   "'the assignment's' where one draw of the two carries it; any class that differs at matched "
                   "response rates"),
        failed_holds="a draw's mean over the wirings without a failed hold; a draw that stops is 'not read' for (f)",
    ),
    part_v=("settled for E161's arms: D2 and DL 'found again' at sets i and j (atlas, fcc7d6e), a lead by rules 3 and "
            "4; E161's record is not rewritten; 'in one set' accepted as a near-tie; E164's arms read the same way "
            "once the score names any beyond the spread at validation2 (point 16)"),
    edits=dict(
        before_the_lanes='none',
        before_the_first_score=[
            "1. the rulings' record: experiments/E164_rulings.json with the same bytes at "
            "results/E164_apl_evenness_stages/rulings.json, never the lock, with the points as ruled, the notes' "
            "provenance and the lock's and the predictions' sha256; the score refuses while it is missing",
            "2. part S's list: QP1 and QP2 on s_arms whatever T shows, while held and not yet read on all eight "
            "wirings; the letter waits on them as on any arm of the list",
            "3. each arm against the draws (entry_classes' versus_draws): at megamat's somata, of record and at "
            "matched response rates, the arm's mean change of |error| minus each draw's and minus the two draws' "
            "mean on the wirings both are read on; not_told_apart within the family's spread",
            "4. (f)'s near-ties: also where 'the weight's' and Q3's mean change is not beyond the draws' mean by more "
            "than the spread, and where 'the assignment's' and exactly one draw is beyond",
            "5. the hemibrain against the seven (a table, no class): for each draw and every arm read on eight "
            "wirings, its change on 'real', the seven's mean and E160's ruling-8 test on the changes",
            "6. part L at matched response rates: part_l_matched from D1L's and D1's coresponse_matched, "
            "part_l_near_tie, the per-reading moves",
            "7. a draw's mean: coresponse_beyond_spread and its matched twin over the arm's wirings without a failed "
            "hold; a draw not held gives None, so (f) reads 'not read'",
            "8. predictions against reads: each arm's committed mean shift, the two draws' mean shift and their "
            "difference",
            "9. in the record and the write-up, not the lock: 2,816 for point 1; D1's 6 and 7 of 8 for point 10; X1's "
            "88.7 % of the calyx's APL->KC synapses",
        ],
        before_a_confirming_read=("only under (a) or (b): experiments/E164_claims.json, as E161's ruling of 16:50, "
                                  "section 2, committed as the last commit before the read"),
    ),
    record=dict(dropped_claw_aplkc=2816, dropped_claw_kcapl=2587, d1_moves_of_8=dict(megamat_kc_soma=6, validation2_k=7),
                d1_moves_of_8_matched=dict(megamat_kc_soma=5, validation2_k=7),
                x1_calyx_aplkc=dict(held=22042, calyx=24858, share=0.887), coresponse_spread_megamat=0.637,
                apl16_on_spread=0.050),
)


def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the two notes' sha256 as they stood when it was written, the lock's and the
    committed predictions' sha256."""
    notes = {n: _sha256_file(H.shared_dir() / n) for n in RULINGS_NOTES}
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, planner=RULINGS_PLANNER, ruled='2026-12-04 10:23', rulings=RULINGS,
        notes_sha256=notes, lock_sha256=_sha256_file(LOCK_COPY), predictions_sha256=_sha256_file(PREDICTIONS_COPY),
        host=_host(), time=_now(), commits=_commits()), default=_json_default))


def write_rulings() -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E164_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before the first score."""
    rec = rulings_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    RULINGS_COPY.write_text(txt)
    tmp = (out_dir() / RULINGS_NAME).with_name(f'.{RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, out_dir() / RULINGS_NAME)
    return rec


def require_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record: experiments/E164_rulings.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../rulings.json, its rulings the code's RULINGS, its lock and predictions
    the committed ones; PermissionError otherwise (ValueError for other rulings). Its sha256 (of the file) in 'sha256'.
    The score refuses without it."""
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
    if rec.get('lock_sha256') != require_lock(check_git)['sha256']:
        raise PermissionError('the rulings are of another lock')
    if rec.get('predictions_sha256') != require_predictions(check_git)['sha256']:
        raise PermissionError('the rulings are of other predictions')
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


def lock_reads() -> pd.DataFrame:
    """`reads_table`'s rows read under the committed lock: the only rows the score reads."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == require_lock()['sha256']].reset_index(drop=True)


def load_variant_run(pt, claw_after: bool = False):
    """The run of an arm's read for E136's score functions (a point with .arm, .panel, .wiring), None if absent or
    read under another lock than the committed one."""
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.panel, pt.wiring), dirs=read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def arm_run(arm: str, wiring: str, panel: str = 'validation2'):
    """An arm's saved run on a wiring and panel (`load_variant_run`), for part V's `arm_run(arm, wiring)`."""
    return load_variant_run(SimpleNamespace(arm=arm, panel=panel, wiring=wiring))


def arm_wirings(arm: str, reads: Optional[pd.DataFrame] = None) -> Tuple[str, ...]:
    """The wirings an arm is read on with all four panels: all eight, else T, else () (incomplete)."""
    from experiments import E136_stage_population_fit as F
    have = set((reads if reads is not None else reads_table()).tag)
    for ws in (F.WIRINGS, F.T_WIRINGS):
        if all(read_tag(arm, p, w) in have for p in PANELS for w in ws):
            return tuple(ws)
    return ()


def apl_off_check(arm: str, reads: pd.DataFrame, wirings: Sequence[str]) -> dict:
    """APL off, the family's (OPEN_POINTS 17, E161's point 3): for an arm of APL_OFF_FAMILY_ARMS, every read's hold has
    a threshold factor of exactly 1 and its APL-off spike counts and responses differ in 0 entries from the family's
    saved run on that panel and wiring."""
    if arm not in APL_OFF_FAMILY_ARMS:
        return dict(apl_off_is_family=None, why='the arm has a threshold factor')
    E161 = _e161()
    fails, n = [], 0
    for w in wirings:
        for panel in PANELS:
            tag = read_tag(arm, panel, w)
            r = reads[reads.tag == tag]
            run = arm_run(arm, w, panel)
            if not len(r) or run is None:
                fails.append(dict(tag=tag, why='read missing'))
                continue
            n += 1
            if float(r.thr_factor.iloc[-1]) != 1.0:
                fails.append(dict(tag=tag, why=f'threshold factor {float(r.thr_factor.iloc[-1])!r}'))
            _, fam = start_point(w, panel)
            d = {k: E161._differ(run.conditions['off'][k], fam.conditions['off'][k]) for k in ('spike_counts',
                                                                                                'responses')}
            if any(v != 0 for v in d.values()):
                fails.append(dict(tag=tag, why=f'APL off differs from the family: {d}'))
    return dict(apl_off_is_family=not fails, n_reads=n, failures=fails,
                note="the APL-off runs are the family's by construction (both APL output scales 0)")


def class_amounts_or_placement(moves: Mapping[str, Optional[bool]]) -> str:
    """(e): 'the amounts'' where Q3 and Q2 move the co-response and Q1 does not; 'the placement's' where Q3 and Q1
    move it and Q2 does not; 'both together' where Q3 moves it otherwise; 'Q3 does not move it' (OPEN_POINTS 7);
    'not read' while one of the three is unknown."""
    if any(moves.get(a) is None for a in ('Q1', 'Q2', 'Q3')):
        return 'not read'
    if not moves['Q3']:
        return 'Q3 does not move it'
    if moves['Q2'] and not moves['Q1']:
        return "the amounts'"
    if moves['Q1'] and not moves['Q2']:
        return "the placement's"
    return 'both together'


def class_weight_or_assignment(q3_moves: Optional[bool], qp_beyond: Mapping[str, Optional[bool]]) -> str:
    """(f): 'the assignment's' where a QP draw lies beyond the family's spread at megamat's somata (either
    direction); else 'the weight's' where Q3 moves the co-response and both draws are within; else 'neither'
    (OPEN_POINTS 8); 'not read' while a draw or Q3 is unknown."""
    if q3_moves is None or any(qp_beyond.get(a) is None for a in CONTROL_ARMS):
        return 'not read'
    if any(qp_beyond[a] for a in CONTROL_ARMS):
        return "the assignment's"
    return "the weight's" if q3_moves else 'neither'


def class_counted_anatomy(moves: Mapping[str, Optional[bool]]) -> Optional[bool]:
    """(g): X1 or X2 moves the co-response toward the flies; None while either is unknown and neither moves it."""
    if moves.get('X1') or moves.get('X2'):
        return True
    if moves.get('X1') is None or moves.get('X2') is None:
        return None
    return False


def class_part_l(d1l: Mapping[str, Optional[bool]], d1: Mapping[str, Optional[bool]]) -> str:
    """(h): 'the move stays' where D1L moves the co-response toward the flies at a reading (megamat's or validation2's
    baseline somata) where E161's D1 did; else "the panel's own odors'"; 'D1 moved it at neither' where D1 did not;
    'not read' while D1L is unknown at a reading where D1 moved it."""
    where = [r for r in ('megamat/kc_soma', 'validation2/k') if d1.get(r)]
    if not where:
        return 'D1 moved it at neither'
    if any(d1l.get(r) is None for r in where):
        return 'not read'
    return 'the move stays' if any(d1l[r] for r in where) else "the panel's own odors'"


def held_changes(rec: Mapping, key: str = 'coresponse', reading: str = CO_READING) -> Tuple[Dict[str, float], float]:
    """An arm's per-wiring changes of |error| at a co-response reading (its classes' `key`: 'coresponse' of record or
    'coresponse_matched'), without the wirings where a hold of the arm failed, and the family's spread there."""
    cc = ((rec.get(key) or {}).get(reading)) or {}
    bad = set(rec.get('failed_wirings') or ())
    return ({str(w): float(x) for w, x in (cc.get('changes') or {}).items() if w not in bad},
            float(cc.get('spread', np.nan)))


def draw_beyond(changes: Mapping[str, float], spread: float, held: bool) -> Optional[bool]:
    """Whether an arm's mean change of |error| (over `changes`, its wirings without a failed hold) lies beyond the
    family's spread, either way (the rulings' edit 7); None for an arm that is not held or has no change."""
    if not held or not changes or not np.isfinite(spread):
        return None
    return bool(abs(float(np.mean(list(changes.values())))) > spread)


def versus_draws(arm: Mapping[str, float], draws: Mapping[str, Mapping[str, float]], spread: float) -> dict:
    """An arm against the draws (the rulings' edit 3): its mean change of |error| minus each draw's, on the wirings
    both are read on, and minus the draws' mean (the mean of each draw's mean), on the wirings the arm and every draw
    are read on; 'not_told_apart' where that difference is within the family's spread. `arm` and `draws`' values:
    per-wiring changes without failed holds."""
    out = dict(spread=spread, per_draw={})
    for d, ch in draws.items():
        ws = sorted(set(arm) & set(ch))
        out['per_draw'][d] = (dict(n_wirings=len(ws), minus_draw=float(np.mean([arm[w] - ch[w] for w in ws])))
                              if ws else dict(n_wirings=0, minus_draw=None))
    ws = sorted(set(arm).intersection(*[set(ch) for ch in draws.values()])) if draws else []
    if not ws:
        return dict(out, wirings=[], arm_mean=None, draws_mean=None, minus_draws_mean=None, not_told_apart=None)
    am = float(np.mean([arm[w] for w in ws]))
    dm = float(np.mean([np.mean([ch[w] for w in ws]) for ch in draws.values()]))
    diff = am - dm
    return dict(out, wirings=ws, arm_mean=am, draws_mean=dm, minus_draws_mean=diff,
                not_told_apart=bool(abs(diff) <= spread) if np.isfinite(spread) else None)


def weight_or_assignment_near_tie(cls: str, cls_matched: str, q3_minus_draws: Optional[float], spread: float,
                                  qp_beyond: Mapping[str, Optional[bool]]) -> Tuple[bool, List[str]]:
    """(f)'s near-ties (the rulings' edit 4, with rule 5's): the class differs at matched response rates; it is "the
    weight's" and Q3's mean change is not beyond the two draws' mean by more than the spread (Q3 does not fall below
    the draws' mean by more than the spread; unknown counts as not beyond); it is "the assignment's" and exactly one
    draw is beyond. Returns (whether, why)."""
    why = []
    if cls != cls_matched:
        why.append(f'the class differs at matched response rates ({cls_matched})')
    if cls == "the weight's" and not (q3_minus_draws is not None and np.isfinite(spread)
                                      and q3_minus_draws < -spread):
        why.append("Q3's mean change is not beyond the two draws' mean by more than the spread")
    if cls == "the assignment's" and sum(bool(qp_beyond.get(a)) for a in CONTROL_ARMS) == 1:
        why.append('exactly one draw is beyond the spread')
    return bool(why), why


def hemibrain_vs_seven(changes: Mapping[str, float]) -> Optional[dict]:
    """E160's ruling 8 on an arm's changes (E160's `hemibrain_yardstick`): its change on the hemibrain wiring, the
    mean over the seven re-drawn wirings, and whether the hemibrain lies further from that mean than the most atypical
    of the seven from the other six's; None unless all eight wirings are given. A lead, no class (rule 4)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    if set(F.WIRINGS) - set(changes):
        return None
    return E160.hemibrain_yardstick({w: float(changes[w]) for w in F.WIRINGS})


def letter_over(classes: Mapping[str, Mapping], identity_failed: bool, waits: Sequence[str] = (),
                reading: str = 'record') -> dict:
    """The entry's letter over LETTER_ARMS (E161's `gain_letter` rule, by E163's `outcome_letter`): (z) if an identity
    is not exact or every letter arm read is not held; no letter while anything in `waits`; no letter, 'a planner is
    asked', if no letter arm is counted; otherwise the first of (a) to (d) over the counted arms (held, with no failed
    hold, APL off the family's). `reading`: E161's LETTER_KEYS reading."""
    from experiments.E163_claw_forms import outcome_letter
    ck, fk, mk = _e161().LETTER_KEYS[reading]
    have = [a for a in LETTER_ARMS if a in classes]
    held = [a for a in have if classes[a].get('held')]
    counted = [a for a in held if not classes[a].get('holds_failed') and classes[a].get('apl_off_is_family') is not False]
    rec = dict(reading=reading, letter_arms=list(LETTER_ARMS), read=have, held=held, counted=counted, carrying=[])
    if identity_failed:
        return dict(rec, letter='z', why='an identity record is not exact')
    if waits:
        return dict(rec, letter=None, why='; '.join(waits))
    if have and not held:
        return dict(rec, letter='z', why='every letter arm is not held (its holds fail on two or more T wirings)')
    if not counted:
        return dict(rec, letter=None, why='no letter arm is counted: no letter, a planner is asked')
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


def fifth_shares(F, names: Sequence[str], ws_of: Mapping[str, Sequence[str]]) -> pd.DataFrame:
    """The shares by fifth under each name (the family and every arm): per wiring, the shares of the KCs, responses and
    co-responses by fifth of the counted amount for the claw number (`counted_fifths`, the same on every wiring) in its
    megamat run by E160's reading of record, with the share of KCs responding to no odor, one to three and four or
    more (E160's `breadth_shares`)."""
    from experiments import E160_coresponders as E160
    kc, claws = count_tables('real')
    fifth = counted_fifths(kc, claws).astype(str)
    rows = []
    for v in names:
        for w in ws_of[v]:
            run = F.load_read(F.ReadPoint(v, 'megamat', w, None))
            if run is None:
                continue
            r = _reading_responses(run, w)
            sh = E160.class_shares(fifth, r.sum(axis=1).reindex(fifth.index))
            br = E160.breadth_shares(r.to_numpy())
            for row in sh.to_dict(orient='records'):
                rows.append(dict(name=v, wiring=w, kind='fifth', **row))
            rows.append(dict(name=v, wiring=w, kind='odors_per_kc', **{f'share_{k}': float(x) for k, x in br.items()}))
    return pd.DataFrame(rows)


def d1_moves(matched: bool = False) -> Dict[str, Optional[bool]]:
    """E161's D1, 'moves the co-response toward the flies' per exploring reading, from E161's classes.json: of record,
    or with `matched` at matched response rates (its 'coresponse_matched')."""
    rec = _read_json(H.results_dir('E161_kc_specific_gains') / 'classes.json')
    key = 'coresponse_matched' if matched else 'coresponse'
    co = (((rec.get('classes') or {}).get('D1') or {}).get(key) or {})
    return {r: (x.get('moves_toward') if isinstance(x, dict) else None) for r, x in co.items()}


def part_v_status(arms: Sequence[str] = ()) -> dict:
    """Part V: atlas's record for E161's D2 and DL (results/.../part_v.json, written by experiments/E164_part_v.py),
    and for `arms` of this experiment (those whose validation2 change lies beyond the spread) atlas's `part_v(arms,
    arm_run=..., source='E164', write=False)`; 'waiting on part V' where the module is absent or cannot read this
    experiment's arms yet."""
    rec = dict(e161=_read_json(out_dir() / 'part_v.json') or 'waiting on part V (no part_v.json)')
    if not arms:
        rec['e164'] = 'no arm of this experiment lies beyond the spread at validation2'
        return rec
    try:
        from experiments import E164_part_v as V
    except ImportError:
        rec['e164'] = 'waiting on part V (experiments/E164_part_v.py is absent)'
        return rec
    try:
        rec['e164'] = V.part_v(list(arms), arm_run=lambda a, w: arm_run(a, w, 'validation2'), source='E164',
                               write=False)
    except (NotImplementedError, FileNotFoundError, KeyError) as e:
        rec['e164'] = f'waiting on part V ({type(e).__name__}: {e})'
    return rec


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score (part S's and the classes, as E161's `part_score`, at fixed scales: nothing held out, megamat read
    against all its flies): every arm read on all four panels of T (or of all eight wirings) through E136's score
    functions as a registered variant against the unrefitted family on the same wirings and flies:
    - score_megamat.csv (per wiring, the means over S and T and the wirings' mean views), score_panels.csv and
      score_panels_all_views.csv (the held-out panels' KC somata), score_apl16.csv and score_apl_effect.csv (E136's
      `apl16_rows`, E139's `apl_effect_parts`), score_coresponse.csv (E161's `coresponse`: E160's of record and at
      matched response rates), score_fifths.csv (`fifth_shares`);
    - classes.json: per arm the comparisons on T (E136's classify), the class on all eight wirings for an arm read there
      (with the all-flies spreads beside), the holds (E161's rule), APL off (`apl_off_check`), the co-response classes
      of record and at matched rates with near-ties, "free on the gate" (three readings), the realism (E161's
      `realism_rows`) and the APL effect; the entry's classes (e) to (h) (`class_amounts_or_placement`,
      `class_weight_or_assignment`, `class_counted_anatomy`, `class_part_l`), part V (`part_v_status`); the letter over
      LETTER_ARMS (`letter_over`) of record, at matched rates and under the all-flies spreads, a differing one a
      near-tie; part S's list (s_arms.json).
    The rulings' edits (notes/E164_rulings_edits.md): the committed rulings' record required (`require_rulings`; its
    sha256 in classes.json and provenance_score.json); QP1 and QP2 on part S's list whatever T shows while held and
    not on all eight wirings, and (f) reading them only on eight; a draw's mean over its wirings without a failed hold
    (`held_changes`, `draw_beyond`); `versus_draws` per arm of record and at matched rates; (f)'s near-ties
    (`weight_or_assignment_near_tie`); score_hemibrain_vs_seven.csv (`hemibrain_vs_seven`, a lead); part L at matched
    response rates against D1's there; the predictions' shifts beside the draws'."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings()
    reads = lock_reads()
    names = [a for a in (arms or [x for p in ('E', 'L') for x in PART_ARMS[p]]) if arm_wirings(a, reads)]
    with _family_module() as F:
        gate = F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
        stages = tuple(F.LOSS_STAGES)
        for a in names:
            F.register_variant(a, load_variant_run)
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
        held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS), stages, F.WIRINGS)
        g_held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS, views=None), stages, F.WIRINGS)
        spreads, g_spreads = mega_spreads(held), mega_spreads(g_held)
        spreads_all = mega_spreads(mega.get(F.FAMILY, {}))
        g_spreads_all = mega_spreads(g_mega.get(F.FAMILY, {}))
        for key in F.SCORED_PANELS:
            k_ = '/'.join(key)
            spreads[k_] = spreads_all[k_] = F._sd(pv[F.FAMILY].get(key, {}).values())
            g_spreads[k_] = g_spreads_all[k_] = F._sd(g_pv[F.FAMILY].get(key, {}).values())
        e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
        bar_check = {}
        for mine, theirs in ((spreads, e139.get('spreads') or {}),
                             (g_spreads, (e139.get('beside') or {}).get('spreads_all_views') or {})):
            for k_, v in theirs.items():
                if k_ in mine:
                    bar_check[f"{'measure' if mine is spreads else 'guard'}/{k_}"] = abs(float(mine[k_]) - float(v))
        badb = {k_: d for k_, d in bar_check.items() if not d <= 1e-9}
        if badb:
            raise RuntimeError(f"the bar's spreads differ from E139's classes.json by more than 1e-9: {badb}")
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
        co, co_status = E161.coresponse_table(F, allv, ws_of)
        fifths = fifth_shares(F, allv, ws_of)
        classes, s_arms, s_matched_only = {}, [], []
        for v in names:
            if v not in mega or F.FAMILY not in mega:
                classes[v] = dict(cls='reads missing')
                continue
            on_t = F.classify(v, stages, mega, pv, spreads, realism, {}, None, guard, wirings=F.T_WIRINGS)
            rec = dict(arm=v, spec=asdict(ARMS[v]), role=ARMS[v].role, wirings=list(ws_of[v]), on_T=on_t)
            failed = E161.holds_failed(v, reads, F.HOLD_TOL)
            fw = E161.failed_wirings(failed)
            n_failed_t = len(fw & set(F.T_WIRINGS))
            rec.update(holds_failed=failed, failed_wirings=sorted(fw), n_wirings_failed=len(fw),
                       n_t_wirings_failed=n_failed_t, held=bool(n_failed_t < len(F.T_WIRINGS) / 2),
                       rates_not_held_on_half=bool(n_failed_t >= len(F.T_WIRINGS) / 2))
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
                           why_no_class=f'holds fail on {n_failed_t} of the T wirings: it stops')
            if rec['apl_off_is_family'] is False:
                rec['for_a_planner'] = "APL off is not the family's: " + json.dumps(rec['apl_off']['failures'])
            rec['coresponse'] = E161.coresponse_classes(co, v, F.FAMILY, fw, wirings=ws_of[v])
            rec['coresponse_matched'] = E161.coresponse_classes(co, v, F.FAMILY, fw, value='matched_error',
                                                                flies='matched_flies_max_error', wirings=ws_of[v])
            rec['coresponse_near_ties'] = E161.coresponse_near_ties(rec['coresponse'], rec['coresponse_matched'])
            mv = rec['coresponse'].get(CO_READING) or {}
            mm = rec['coresponse_matched'].get(CO_READING) or {}
            rec['moves_toward'] = bool(mv.get('moves_toward')) if mv else None
            rec['moves_toward_matched'] = bool(mm.get('moves_toward')) if mm else None
            rec['moves_toward_by_reading'] = {r: x.get('moves_toward') for r, x in rec['coresponse'].items()}
            rec['moves_toward_by_reading_matched'] = {r: x.get('moves_toward')
                                                      for r, x in rec['coresponse_matched'].items()}
            # the rulings' edit 7: the mean over the wirings without a failed hold; None for an arm not held
            for key, suffix in (('coresponse', ''), ('coresponse_matched', '_matched')):
                ch, sp = held_changes(rec, key)
                rec[f'coresponse_mean_change{suffix}'] = float(np.mean(list(ch.values()))) if ch else None
                rec[f'coresponse_beyond_spread{suffix}'] = draw_beyond(ch, sp, rec['held'])
            moved_stage = bool(on_t['megamat'].get('complete') and abs(on_t['megamat']['change']) > spreads['stage'])
            moved_co = any(x.get('moved_beyond_spread_T') for x in rec['coresponse'].values())
            moved_co_m = any(x.get('moved_beyond_spread_T') for x in rec['coresponse_matched'].values())
            rec.update(moved_stage_on_T=moved_stage, moved_coresponse_on_T=moved_co,
                       moved_coresponse_on_T_matched=moved_co_m)
            if len(ws_of[v]) < len(F.WIRINGS) and rec['held'] and ARMS[v].part == 'E':
                if moved_stage or moved_co:
                    s_arms.append(v)
                elif moved_co_m:
                    s_matched_only.append(v)
            arm_gate = rec.get('all_eight') or on_t
            gate_all = (rec.get('beside_all_flies_spreads') or {}).get('record') or rec['on_T_all_flies_spreads']
            for key, cc, gg in (('free_on_the_gate', rec['coresponse'], arm_gate),
                                ('free_on_the_gate_matched', rec['coresponse_matched'], arm_gate),
                                ('free_on_the_gate_all_flies_spreads', rec['coresponse'], gate_all)):
                ok, why = E161.free_on_the_gate(cc, gg, failed)
                rec[key], rec[f'{key}_failed_on'] = bool(ok), why
            v2 = (arm_gate.get('panels') or {}).get('validation2/validation2/on') or {}
            rec['validation2_change'] = v2.get('change')
            rec['validation2_beyond_spread'] = (bool(abs(v2['change']) > spreads['validation2/validation2/on'])
                                                if v2.get('complete') else None)
            rec['realism'] = E161.realism_rows(reads, v)
            rec['apl_effect'] = {w: {k_: x for k_, x in d.items() if k_.endswith(('_pattern', '_loss'))
                                     or k_ == 'mean_effect'} for w, d in parts.get(v, {}).items()}
            classes[v] = rec

        def moves_of(key: str) -> Dict[str, Optional[bool]]:
            # an arm read on T only (not sent to part S) does not move it (OPEN_POINTS 7); None while unread
            out = {}
            for a in ARMS:
                c = classes.get(a)
                if not c or c.get('cls') == 'reads missing':
                    out[a] = None
                elif len(c.get('wirings', ())) < len(F.WIRINGS):
                    out[a] = None if a in s_arms else False
                else:
                    out[a] = bool(c.get(key))
            return out
        # the rulings' edit 2: the draws go to part S whatever T shows, while held and not read on all eight wirings
        for a in CONTROL_ARMS:
            c = classes.get(a) or {}
            if (c.get('held') and c.get('cls') != 'reads missing' and len(ws_of.get(a, ())) < len(F.WIRINGS)
                    and a not in s_arms):
                s_arms.append(a)
        moves, moves_m = moves_of('moves_toward'), moves_of('moves_toward_matched')
        # (f) reads the draws on the eight wirings Q3's class is on (the rulings' edit 2): None while on T only
        qp_on_t = {s_: {a: (classes.get(a) or {}).get(f'coresponse_beyond_spread{s_}') for a in CONTROL_ARMS}
                   for s_ in ('', '_matched')}
        qp_beyond, qp_beyond_m = ({a: (None if len(ws_of.get(a, ())) < len(F.WIRINGS) else x[a]) for a in CONTROL_ARMS}
                                  for x in (qp_on_t[''], qp_on_t['_matched']))
        d1, d1_m = d1_moves(), d1_moves(matched=True)
        d1l_on8 = 'D1L' in classes and len(classes['D1L'].get('wirings', ())) == len(F.WIRINGS)
        d1l, d1l_m = ({r: ((classes['D1L'].get(k) or {}).get(r)) for r in E161.CO_GATE_READINGS} if d1l_on8 else {}
                      for k in ('moves_toward_by_reading', 'moves_toward_by_reading_matched'))
        # the rulings' edit 3: each arm against the draws, of record and at matched response rates
        vs_draws = {}
        for key, suffix in (('coresponse', 'record'), ('coresponse_matched', 'matched')):
            draws = {a: held_changes(classes[a], key)[0] for a in CONTROL_ARMS
                     if (classes.get(a) or {}).get('held') and a in names}
            for a in names:
                if a in CONTROL_ARMS or (classes.get(a) or {}).get('cls') == 'reads missing':
                    continue
                ch, sp = held_changes(classes[a], key)
                vs_draws.setdefault(a, {})[suffix] = (versus_draws(ch, draws, sp) if len(draws) == len(CONTROL_ARMS)
                                                      else dict(not_told_apart=None, why='a draw is not read or held'))
        # the rulings' edit 5: the hemibrain against the seven, for the draws and every arm read on eight wirings
        hb_rows = []
        for a in names:
            c = classes.get(a) or {}
            if len(ws_of.get(a, ())) != len(F.WIRINGS) or c.get('cls') == 'reads missing':
                continue
            for key, suffix in (('coresponse', 'record'), ('coresponse_matched', 'matched')):
                cc = ((c.get(key) or {}).get(CO_READING)) or {}
                y = hemibrain_vs_seven(cc.get('changes') or {})
                if y is not None:
                    hb_rows.append(dict(arm=a, role=ARMS[a].role, reading=CO_READING, rates=suffix,
                                        failed_wirings=' '.join(c.get('failed_wirings') or ()), **y))
        hb = pd.DataFrame(hb_rows)
        entry_classes = dict(
            amounts_or_placement=class_amounts_or_placement(moves),
            amounts_or_placement_matched=class_amounts_or_placement(moves_m),
            weight_or_assignment=class_weight_or_assignment(moves.get('Q3'), qp_beyond),
            weight_or_assignment_matched=class_weight_or_assignment(moves_m.get('Q3'), qp_beyond_m),
            counted_anatomy=class_counted_anatomy(moves), counted_anatomy_matched=class_counted_anatomy(moves_m),
            part_l=class_part_l(d1l, d1), part_l_matched=class_part_l(d1l_m, d1_m), d1_moves=d1,
            d1_moves_matched=d1_m, d1l_moves=d1l, d1l_moves_matched=d1l_m, moves=moves, moves_matched=moves_m,
            qp_beyond=qp_beyond, qp_beyond_matched=qp_beyond_m, qp_beyond_on_T=qp_on_t[''],
            qp_beyond_on_T_matched=qp_on_t['_matched'], versus_draws=vs_draws,
            hemibrain_vs_seven=hb.to_dict(orient='records'))
        for k_ in ('amounts_or_placement', 'counted_anatomy', 'part_l'):
            entry_classes[f'{k_}_near_tie'] = bool(entry_classes[k_] != entry_classes[f'{k_}_matched'])
        q3v = (vs_draws.get('Q3') or {}).get('record') or {}
        entry_classes['weight_or_assignment_near_tie'], entry_classes['weight_or_assignment_near_tie_why'] = \
            weight_or_assignment_near_tie(entry_classes['weight_or_assignment'],
                                          entry_classes['weight_or_assignment_matched'], q3v.get('minus_draws_mean'),
                                          float(q3v.get('spread', np.nan)), qp_beyond)
        v2_arms = [a for a in names if (classes.get(a) or {}).get('validation2_beyond_spread')]
        idents = {pth.stem.split('_', 1)[1]: _read_json(pth) for pth in out_dir().glob('identity_*.json')}
        identity_failed = any(r.get('exact') is not True or r.get('lock_sha256') != lock['sha256']
                              for r in idents.values())
        waits = []
        if co_status != 'read':
            waits.append(f'the co-response is not read ({co_status})')
        missing = [a for a in LETTER_ARMS if a not in names]
        if missing:
            waits.append(f'letter arms not read on every T wiring: {missing}')
        if s_arms:
            pend = [a for a in s_arms if len(ws_of.get(a, ())) < len(F.WIRINGS)]
            if pend:
                waits.append(f'arms wait on part S: {pend}')
        letters = {k_: letter_over(classes, identity_failed, waits, k_) for k_ in E161.LETTER_KEYS}
        letter = dict(letters['record'], letter_matched=letters['matched']['letter'],
                      letter_all_flies_spreads=letters['all_flies_spreads']['letter'],
                      letter_near_tie=bool(len({x['letter'] for x in letters.values()}) > 1), readings=letters,
                      rule_2=("E160 read the co-response not usable by rule 2 (its (e)): named beside every letter; no "
                              "choice rests on the co-response"))
        controls = {a: dict(cls=classes[a].get('cls'), free_on_the_gate=classes[a].get('free_on_the_gate'),
                            moves_toward=classes[a].get('moves_toward'), held=classes[a].get('held'),
                            beyond_spread=classes[a].get('coresponse_beyond_spread'))
                    for a in CONTROL_ARMS if a in classes}
        preds = _read_json(PREDICTIONS_COPY).get('predictions') or {}
        draws_shift = [(preds.get(a) or {}).get('mean_shift') for a in CONTROL_ARMS]
        draws_shift = float(np.mean(draws_shift)) if all(isinstance(x, (int, float)) for x in draws_shift) else None
        against = {}
        for a in names:
            shift = (preds.get(a) or {}).get('mean_shift')
            shift = float(shift) if isinstance(shift, (int, float)) and np.isfinite(shift) else None
            against[a] = dict(predicted=(preds.get(a) or {}).get('direction'), moves_toward=moves.get(a),
                              mean_change=(float(np.mean(list(((classes.get(a) or {}).get('coresponse') or {}).get(
                                  CO_READING, {}).get('changes', {}).values())))
                                  if ((classes.get(a) or {}).get('coresponse') or {}).get(CO_READING, {}).get('changes')
                                  else None),
                              predicted_mean_shift=shift, draws_mean_shift=draws_shift,
                              shift_minus_draws=(shift - draws_shift if shift is not None and draws_shift is not None
                                                 else None))
        d = out_dir()
        pd.DataFrame(mrows).to_csv(d / 'score_megamat.csv', index=False)
        fam_off = [a for a in names if (classes.get(a) or {}).get('apl_off_is_family') is True]
        for tab in (panels, g_panels):
            if len(tab) and 'condition' in tab.columns:
                tab['apl_off_family_by_construction'] = tab['arm'].isin(fam_off) & (tab['condition'] == 'off')
        panels.to_csv(d / 'score_panels.csv', index=False)
        g_panels.to_csv(d / 'score_panels_all_views.csv', index=False)
        # after score_panels.csv: part V's six_change reads this score's table, not the previous score's
        part_v = part_v_status(v2_arms)
        apl.to_csv(d / 'score_apl16.csv', index=False)
        pd.DataFrame(eff_rows).to_csv(d / 'score_apl_effect.csv', index=False)
        co.to_csv(d / 'score_coresponse.csv', index=False)
        fifths.to_csv(d / 'score_fifths.csv', index=False)
        hb.to_csv(d / 'score_hemibrain_vs_seven.csv', index=False)
        provisional = co_status != 'read'
        out = dict(stages=list(stages), measure=F.MEASURE, stage_classes=cl, arms=names, reference=F.FAMILY,
                   letter=letter, letter_arms=list(LETTER_ARMS), control_arms=list(CONTROL_ARMS),
                   entry_classes=entry_classes, part_v=part_v, predictions_against_reads=against,
                   identities={w: r.get('exact') for w, r in idents.items()}, rulings_sha256=rul['sha256'],
                   spreads=spreads, spreads_all_views=g_spreads, spreads_bar_check_e139=bar_check,
                   spreads_all_flies=spreads_all, spreads_all_flies_all_views=g_spreads_all,
                   coresponse_status=co_status, hold_form=E161.HOLD_FORM, lock_sha256=lock['sha256'],
                   predictions_sha256=_sha256_file(PREDICTIONS_COPY) if PREDICTIONS_COPY.exists() else None,
                   s_arms=s_arms, s_arms_provisional=provisional, controls=controls, classes=classes, time=_now(),
                   host=_host())
        _write_json(d / 'classes.json', out)
        _write_json(d / 's_arms.json', dict(arms=s_arms, provisional=provisional,
                                            moved_at_matched_rates_only=s_matched_only,
                                            rule=OPEN_POINTS[14],
                                            draws_on_s=RULINGS['f_and_the_controls']['draws_on_s'],
                                            coresponse_status=co_status, time=_now(),
                                            host=_host()))
        _write_json(d / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock=lock['sha256'], rulings=rul['sha256'],
            stage_lock=R.require_lock().get('sha256'), gate_measure=gate['gate'].get('measure'),
            seconds=round(time.time() - t0, 1), host=_host(), time=_now(), arms=names, **_commits()))
    return dict(letter=letter['letter'], why=letter['why'], classes={v: c.get('cls') for v, c in classes.items()},
                entry_classes={k_: v for k_, v in entry_classes.items() if isinstance(v, (str, bool, type(None)))})


# ---------------------------------------------------------------------------
# the model-output archive's params.csv (no simulation)

VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'hold_form', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'target_on', 'target_off', 'rate_on', 'rate_off', 'max_count_on',
    'max_count_off', 'kc_thr_factor_min', 'kc_thr_factor_max', 'thr_max_over_min', 'wAPLKC_kc_cv', 'wKCAPL_kc_cv',
    'claws_zero_share', 'weights_sha256', 'kcapl_sha256', 'breadth_sha256', 'input_sha256')
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response', 'one_row_per_claw',
                                'pn_claw_to_apl', 'prat_boutons', 'prat_claws', 'use_connectome_APL_weights')


def _provenance_kws() -> Dict[str, dict]:
    out = {}
    for p in sorted(out_dir().glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'))
    return out


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E161's `write_variants`): one row per
    read the archive holds (read/<tag>_run.json), with the arm, its role, part, panel and wiring, the arm's definition
    (the APL->KC shape, the KC->APL weights, D1L's power), the stimuli D1L kept, its pre-pass, the family's saved run the
    read started from, a description (kind), VARIANT_READ_COLUMNS from the tag's row of `reads_table`, the model's
    keyword arguments and the wiring's fit from the lane's provenance, and where and when it ran. A run with no row in
    the reads, or a tag twice, is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    kws = _provenance_kws()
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
        pre = d.get('prepass') or {}
        keep = d.get('keep')
        r = dict(tag=tag, variant=tag, arm=arm, role=spec.get('role'), part=spec.get('part'), panel=get('panel'),
                 wiring=get('wiring'), reading=d.get('reading', 'read'), model=d.get('model'), subdir='read',
                 aplkc_shape=spec.get('aplkc'), kcapl_shape=spec.get('kcapl'), thr_power=spec.get('thr_power'),
                 n_stimuli_kept=None if keep is None else len(keep), prepass_thr_factor=pre.get('thr_factor'),
                 prepass_fixed_thr=pre.get('fixed_thr'), start_run=d.get('start_run'))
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
    ap.add_argument('--part', required=True, choices=('lock', 'a', 'identity', 'read', 'rulings', 'score',
                                                      'variants'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--arms', nargs='+', help="--part read: arms, a part's name (E, L) for its arms, or S for "
                                              "s_arms.json's (the arms part S reads on the S wirings)")
    ap.add_argument('--wirings', default='T', help="T, S, all, or a comma-separated list of wirings")
    ap.add_argument('--wiring', nargs='+', default=['real'], help='--part identity: the wirings')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f"E164 lock: {LOCK_COPY} and {lock_path()} ({len(rec['open_points'])} open points); commit it",
              flush=True)
    elif a.part == 'a':
        print(json.dumps(part_a(), indent=1, default=_json_default), flush=True)
    elif a.part == 'identity':
        print(json.dumps(part_identity(a.wiring), indent=1, default=_json_default), flush=True)
    elif a.part == 'read':
        if not a.arms:
            raise SystemExit('--part read needs --arms')
        arms = [x for name in a.arms for x in (PART_ARMS[name] if name in ('E', 'L') else
                                                (_read_json(out_dir() / 's_arms.json').get('arms') or [])
                                                if name == 'S' else (name,))]
        with _family_module() as F:
            F.require_gate()
        part_read(a.lane, arms, wirings_of(a.wirings), a.reverse, a.reclaim)
    elif a.part == 'rulings':
        rec = write_rulings()
        print(f"E164 rulings: {RULINGS_COPY} and {out_dir() / RULINGS_NAME} (notes {rec['notes_sha256']}); commit it",
              flush=True)
    elif a.part == 'score':
        print(json.dumps(part_score(a.arms), indent=1, default=_json_default), flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()

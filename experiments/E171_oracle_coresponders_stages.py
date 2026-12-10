#!/usr/bin/env python3
"""E171, the oracle co-responder suppression in the best family under the stage target, with the same oracle on the
family without its breadth weighting of APL (experiment_priorities.md, E171; proposed by hal 2026-12-07 about 11:10 at
Tom's request, planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 11:18; the planner's open
points in notes/E171_open_points.md). E14's oracle made again at fixed scales with both response rates held: the
APL->KC weights of a set of KCs multiplied by a dose; no fit, no search, no gate adopted, no glomerulus named, no
olfsysm change.

Bases (BASES): F, the unrefitted best family on its eight wirings (S = real, P1, P2, M1; T = P3, P4, M2, M3, as in E136
and E139), each read starting from the family's saved run on the panel (E161's `start_point`); K, E161's K0 (the family
with the breadth exponent of APL->KC at 0), from E161's saved K0 reads; S, the fit's start (the family's calyx at the PN
normalization's additive term 1000, E139's F_inhadd1000 reads), megamat only; A1, the fit of all megamat stages (E136's
A1 at its fitted point, its saved megamat runs: the fit's best evaluation on S, its reads on T), megamat only, added on
Tom's word of 2026-12-07 (RULINGS). Every read holds its start run's own two response counts (E139's hold as E161 rules
it: the threshold with APL off, then one factor on APL->KC with KC->APL and bouton->APL tied, brackets 0.1 to 10 from
the start).

Sets (fixed in the lock from each base's own megamat run, on raw counts at two or more spikes; no fly value enters a
set; megamat's set is applied on all four inputs; `set_n`, `set_x`, `draw_matched`, `set_v`, `base_sets`):
- N: the base's KCs responding to N_MIN_ODORS or more megamat odors with APL on;
- X: KCs ordered by the number of megamat odors they respond to with APL off, then by their summed APL-off spike count
  (both descending), then by KC id (ascending); the fewest from the top that hold X_SHARE of the APL-off co-responses
  (a KC at k odors holds k (k - 1) / 2);
- R1, R2: draws outside the base's N, matched to N in size, KC type and claw number (`draw_matched`; seeds
  [SET_SEED, draw, the wiring's seed index, the base's seed code]);
- V (base F only): N's rule on the family's validation2 run, cut to N's size (broadest first, ties as X's, on the APL-on
  run) when it holds more than V_CUT_RATIO times N's KCs;
- beside, in part A only: E14's ester rule on megamat (APL off, one of 2h, IaA, pa and one of 2-but, eb, ep) and N by
  E160's reading of record (the curve, the flies' noise and criterion: fly values enter it, so it is not of record).

The form (`oracle_weights`, `weights_of`): on the base's normalized per-claw APL->KC weights before the breadth factor
(E83's `wiring_parts` wnorm: the counted synapses times one constant), a set KC's claws with no counted APL synapse
first take their claw-number group's mean count per claw (E164's m_G, in the same unit); then every claw of the set's
KCs is multiplied by the dose, and the table goes on as it is (RESCALE 'none': the dose is a multiplication and
nothing else, so the rest's weights are the base's until the hold; the planner's ruling, notes/E171_rulings.md,
RULINGS['rescale']); then the base's breadth factor (F and S at exponent 2, K at 0; E161's `weighted`). One arm
beside, F-Nsum, keeps the superseded lock's form (its ArmSpec's rescale 'pre_breadth_sum', as E164's arms: the dosed
table rescaled to the base's summed weight before the breadth factor). E14's form (an arm with fill False) skips the
fill. KC->APL, APL->bouton and KC-KC are the family's. The hold's one factor scales APL->KC, KC->APL and bouton->APL
together, so the form's constant is not cosmetic: the rescaled and unrescaled tables differ by one constant on
APL->KC, which the tied hold turns into a different APL activity and output to the boutons. The probe of the hold at
x1000 on the hemibrain's megamat input (`probe_hold`, probe_hold_<tag>.json) found both forms inside the bracket, the
unrescaled one's factor below 1 (F-N 0.66, F-X 0.90) and the rescaled one's above (1.32, 1.39). Without the rescale
x1000 silences F-N's set (its APL-on response rate 0.009, the rest's 0.108); under it the dose saturates (the set can
take at most all of the weight; 0.088, the rest's 0.092). part A's part_a_weights.csv gives the weights' guides.

Arms (ARMS; a variant is an arm at a dose, '<arm>_x<dose>'; a read is a variant on one wiring with one panel's input,
'<arm>_x<dose>_<panel>_<wiring>'): F-N (x2, x4, x8, x32, x1000, four panels), F-X, K-N, K-X (x4, x1000, four panels),
F-R1, F-R2, K-R1, K-R2 (x4, x1000, megamat), F-V (x4, x1000, megamat and validation2), F-Ne14 (E14's form, x4, x1000,
megamat), F-Nsum (F-N with the rescale, x1000, megamat), S-N (the fit's start, x4, x1000, megamat), A1-N (the fit of
all megamat stages, its own N, x4, x1000, megamat): 504 reads. A further base is one BaseSpec in BASES (its source in
`start_of`, its kwargs in `base_kws`) and an arm one ArmSpec in ARMS.

Parts (CLI `--part`):
- a (part A, no simulation): from the bases' saved runs and the counts on the eight wirings (`part_a`): the sets'
  sizes, type mix, claw numbers, lead glomeruli, shares of APL's weight and of zero-count claws, and their overlaps
  (part_a_sets.csv, part_a_overlaps.csv); part O's table bound per set (E160's part O on the base's saved megamat soma
  table by the reading of record, part_a_table_bound.csv); the planner's probes reproduced (part_a_probes.csv); the
  summed APL->KC weight after the breadth factor per arm and dose, in both forms (open point 3, part_a_weights.csv,
  with each arm's own form); K0's saved runs and their hold counts (open point 8, part_a_k0_runs.csv); E14's random arms
  (open point 4, part_a_e14_random.csv); part_a.json and provenance_part_a.json;
- probe (open point 3, a model run outside the reads): `--arms F-N --dose 1000 --wirings real`, one hold of each form
  (rescaled and not) on one wiring and panel, to probe_hold_<tag>.json (`probe_hold`);
- lock: experiments/E171_lock.json and results/.../lock.json, byte-identical (`lock_contents`: the set rules, the sets
  per base and wiring, the doses, the form, the seeds, the start runs with their hashes, the hold's counts, the classes
  and the planner's chances, the rulings); commit it before any read;
- identity (part I, a model run): F and K on the four panels, S and A1 on megamat, through the arms' path at dose 1
  without the fill against their saved runs, 0 differing counts and responses, both holds at factor 1, on
  IDENTITY_WIRINGS (`identity_on`); the tests run it only with E171_RUN_IDENTITY=1;
- read: `--lane <host>-<n>` with `--arms <arm> ... --wirings T|S|all [--reverse]` or `--index <i> [<j>-<k> ...]`
  (reads of `planned_reads()`, indexed 0 to 503) (`part_read`), after the committed lock and an exact identity;
- score: the read list (`read_list`) and the classes fixed in the entry (CLASSES); the score itself is
  experiments/E171_score.py;
- variants: variants.csv, one row per read the archive holds, for the model-output archive's params.csv
  (`write_variants`; archive_tools/archive_model_outputs.py reads it).

Outputs: results/E171_oracle_coresponders_stages/ (part_a_*.csv, part_a.json, provenance_part_a.json, lock.json,
identity_<wiring>.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/); runs in
outputs/E171_oracle_coresponders_stages/read/ and data/model_outputs/E171_oracle_coresponders_stages/read/ (E134's
step-3 layout), each with <tag>_factors.parquet (every KC's type, claws, set, counts, weights to and from APL, breadth
and threshold).

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change (the weights set in place on
the built simulator, as E161's and E164's are); no input factor; no KC recording enters a weight or a set; nothing
published.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E171_oracle_coresponders_stages --part a
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E171_oracle_coresponders_stages --part probe --arms F-N --dose 1000 --wirings real
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E171_oracle_coresponders_stages --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E171_oracle_coresponders_stages --part read --lane <host>-<n> --index <i>-<j> ... [--reverse]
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
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E171_oracle_coresponders_stages'
SCRIPT = 'experiments/E171_oracle_coresponders_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E171_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 11:18'
ENTRY = ("experiment_priorities.md item E171 (proposed by hal 2026-12-07 about 11:10 at Tom's request; approved by Tom "
         "about 11:15 in hal's terminal, the K0 arms added on his question of about 11:20; planned by " + PLANNER
         + "; claimed by hal 2026-12-07 11:44)")
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the family's breadth exponent (E83's BREADTH_K)
FAMILY_EXP = 2.0
# N's rule: four or more megamat odors with APL on (part O's rule, E160)
N_MIN_ODORS = 4
# X's rule: the fewest broadest-without-APL KCs that hold half of the APL-off co-responses
X_SHARE = 0.5
# V is cut to N's size when it holds more than this many times N's KCs (open point 7)
V_CUT_RATIO = 2.0
# the draws' seeds: [SET_SEED, draw, the wiring's seed index, the base's seed code]
SET_SEED = 171
DRAWS: Dict[str, int] = {'R1': 1, 'R2': 2}
# a response: two or more spikes (the unit the hold uses; the saved runs' responses)
SPIKES = 2.0
# E14's ester rule (part A only)
FRUITY: Tuple[str, ...] = ('2h', 'IaA', 'pa')
SMALL: Tuple[str, ...] = ('2-but', 'eb', 'ep')
# the form of record: the dosed table as it is, the dose a multiplication and nothing else (the planner's ruling,
# RULINGS['rescale']); 'pre_breadth_sum' rescales it to the base's summed weight before the breadth factor (E164's
# arms' path; the superseded lock's form, kept by F-Nsum, part A's weights table and the probes)
RESCALE = 'none'
RESCALES: Tuple[str, ...] = ('pre_breadth_sum', 'none')
# the planner's ruling on the rescale, in the shared directory, and its sha256 as saved
RULINGS_NOTE = 'notes/E171_rulings.md'
RULINGS_NOTE_SHA256 = '9a7e4c57b93baa4e54d1fbc85c91251bb37c32b042d9f4ccbb4059d172b23cee'
# the hold's bracket on the APL factor from the read's start (E161's HOLD_FORMS['E139'])
APL_BRACKET: Tuple[float, float] = (0.1, 10.0)
CO_READING = 'megamat/kc_soma'
# part I's wirings (the entry: one wiring per panel)
IDENTITY_WIRINGS: Tuple[str, ...] = ('real',)
IDENTITY_DOSE = 1.0
# the APL-off condition (E161's)
APL_OFF: Dict[str, float] = {'wAPLKC_scale': 0.0, 'wAPLPN_scale': 0.0}


@dataclass(frozen=True)
class BaseSpec:
    """One base.

    Attributes:
        name: 'F', 'K', 'S', 'A1'.
        apl_exp: the breadth exponent of its APL->KC weights (E161's `weighted`).
        source: where its start runs are (`start_of`): 'family' (E161's `start_point`), 'E161:K0' (E161's saved K0
            reads), 'E139:F_inhadd1000' (E139's saved reads at the additive term 1000), 'E136:A1' (E136's
            `megamat_runs` of A1 under E139's measure).
        pn_rung: the PN normalization's additive term of its model (None: the family's normalization).
        panels: the panels it has start runs on.
        seed: its code in the draws' seeds.
        description: in plain words.
    """
    name: str
    apl_exp: float
    source: str
    pn_rung: Optional[float] = None
    panels: Tuple[str, ...] = PANELS
    seed: int = 0
    description: str = ''


BASES: Dict[str, BaseSpec] = {b.name: b for b in (
    BaseSpec('F', FAMILY_EXP, 'family', seed=0, description='the unrefitted best family at fixed scales'),
    BaseSpec('K', 0.0, 'E161:K0', seed=1,
             description='the family without its breadth weighting of APL->KC (E161 K0, exponent 0)'),
    BaseSpec('S', FAMILY_EXP, 'E139:F_inhadd1000', pn_rung=1000.0, panels=('megamat',), seed=2,
             description="the fit's start: the family's calyx at the PN normalization's additive term 1000 (E139)"),
    BaseSpec('A1', FAMILY_EXP, 'E136:A1', panels=('megamat',), seed=3,
             description="the fit of all megamat stages (E136's A1 at its fitted point, measure strength by odor; its "
                         "PN normalization searched with the calyx); added on Tom's word of 2026-12-07"),
)}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name ('<base>-<set>'; E14's form 'F-Ne14').
        base: its base (BASES).
        set: the set whose APL->KC weights it doses: 'N', 'X', 'R1', 'R2', 'V'.
        doses: the doses read.
        panels: the inputs read.
        fill: whether a set KC's zero-count claws take m_G first (False: E14's form).
        rescale: its form after the dose (RESCALES; RESCALE, 'none', of record; 'pre_breadth_sum' for F-Nsum alone).
        role: 'letter' (F-N, the outcome's arm), 'bases' (Tom's question), 'control' (the draws), 'beside'.
        description: in plain words.
    """
    name: str
    base: str
    set: str
    doses: Tuple[float, ...] = (4.0, 1000.0)
    panels: Tuple[str, ...] = PANELS
    fill: bool = True
    rescale: str = RESCALE
    role: str = 'bases'
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('F-N', 'F', 'N', (2.0, 4.0, 8.0, 32.0, 1000.0), role='letter',
            description="the family's N, E14's whole ladder and x32 (the planner's ruling)"),
    ArmSpec('F-X', 'F', 'X', description='the family, X'),
    ArmSpec('K-N', 'K', 'N', description="K0's N"),
    ArmSpec('K-X', 'K', 'X', description='K0, X'),
    ArmSpec('F-R1', 'F', 'R1', panels=('megamat',), role='control', description="the family, draw 1 outside its N"),
    ArmSpec('F-R2', 'F', 'R2', panels=('megamat',), role='control', description="the family, draw 2 outside its N"),
    ArmSpec('K-R1', 'K', 'R1', panels=('megamat',), role='control', description="K0, draw 1 outside its N"),
    ArmSpec('K-R2', 'K', 'R2', panels=('megamat',), role='control', description="K0, draw 2 outside its N"),
    ArmSpec('F-V', 'F', 'V', panels=('megamat', 'validation2'), role='beside',
            description="the family, validation2's set"),
    ArmSpec('F-Ne14', 'F', 'N', panels=('megamat',), fill=False, role='beside',
            description="the family's N in E14's form (no fill)"),
    ArmSpec('F-Nsum', 'F', 'N', (1000.0,), panels=('megamat',), rescale='pre_breadth_sum', role='beside',
            description="the family's N with the superseded lock's rescale to the base's summed weight (the planner's "
                        "ruling)"),
    ArmSpec('S-N', 'S', 'N', panels=('megamat',), role='beside', description="the fit's start, its N"),
    ArmSpec('A1-N', 'A1', 'N', panels=('megamat',), role='beside',
            description="the fit of all megamat stages, its own N (Tom, 2026-12-07)"),
)}
SETS: Tuple[str, ...] = ('N', 'X', 'R1', 'R2', 'V')


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results' in tests


def out_dir() -> Path:
    """<shared>/results/E171_oracle_coresponders_stages/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E171_oracle_coresponders_stages/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E171_oracle_coresponders_stages/[<part>/] (created)."""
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


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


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


def _e164():
    from experiments import E164_apl_evenness_stages as E164
    return E164


def _ids(x) -> List:
    """KC ids as plain Python values, sorted."""
    return sorted(v.item() if hasattr(v, 'item') else v for v in x)


# ---------------------------------------------------------------------------
# names

def variant(arm: str, dose: float) -> str:
    """'<arm>_x<dose>', e.g. 'F-N_x4'."""
    if arm not in ARMS:
        raise ValueError(f'{arm=}')
    return f'{arm}_x{float(dose):g}'


def read_tag(arm: str, dose: float, panel: str, wiring: str) -> str:
    """'<arm>_x<dose>_<panel>_<wiring>', e.g. 'F-N_x1000_megamat_P3'; ValueError for a dose or panel the arm does not
    read."""
    spec = ARMS.get(arm)
    if spec is None or float(dose) not in tuple(map(float, spec.doses)) or panel not in spec.panels:
        raise ValueError(f'{arm=} {dose=} {panel=}')
    return f'{variant(arm, dose)}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, float, str, str]:
    """(arm, dose, panel, wiring) of a read tag (`read_tag`)."""
    v, panel, wiring = str(tag).rsplit('_', 2)
    arm, _, dose = v.rpartition('_x')
    read_tag(arm, float(dose), panel, wiring)
    return arm, float(dose), panel, wiring


def planned_reads(arms: Optional[Sequence[str]] = None, wirings: Optional[Sequence[str]] = None
                  ) -> List[Tuple[str, float, str, str]]:
    """(arm, dose, panel, wiring) of every read of `arms` (default every arm in ARMS) on `wirings` (default E136's
    eight, T first), in a forward lane's order: per wiring, per arm, per dose, per panel."""
    arms = tuple(ARMS) if arms is None else tuple(arms)
    if wirings is None:
        from experiments import E136_stage_population_fit as F
        wirings = tuple(F.T_WIRINGS) + tuple(F.S_WIRINGS)
    bad = [a for a in arms if a not in ARMS]
    if bad:
        raise ValueError(f'unknown arms {bad}')
    return [(a, float(d), p, w) for w in wirings for a in arms for d in ARMS[a].doses for p in ARMS[a].panels]


# ---------------------------------------------------------------------------
# the set rules (pure; the tests plant tables)

def _kc_frame(df: pd.DataFrame) -> pd.DataFrame:
    """A KCs x odors table indexed by KC id alone (the kc_id level where the index has several)."""
    out = df.copy()
    if isinstance(out.index, pd.MultiIndex) or (out.index.names and 'kc_id' in out.index.names):
        out.index = pd.Index(np.asarray(out.index.get_level_values('kc_id')), name='kc_id')
    return out


def responds(spikes: pd.DataFrame, spikes_min: float = SPIKES) -> pd.DataFrame:
    """1 / 0 per KC and odor: SPIKES or more spikes (the saved runs' responses)."""
    s = _kc_frame(spikes).astype(float)
    return (s >= spikes_min).astype(float)


def n_odors(resp: pd.DataFrame) -> pd.Series:
    """Per KC (kc_id), the number of odors with a response in a 1 / 0 table."""
    r = _kc_frame(resp).astype(float)
    return (r > 0.5).sum(axis=1).astype(int)


def set_n(resp_on: pd.DataFrame, min_odors: int = N_MIN_ODORS) -> List:
    """N: the KCs (sorted ids) responding to `min_odors` or more odors with APL on."""
    k = n_odors(resp_on)
    return _ids(k.index[k >= int(min_odors)])


def broad_order(resp: pd.DataFrame, spikes: pd.DataFrame) -> List:
    """KCs by their number of odors in `resp`, then by their summed spike count in `spikes` (both descending), then by
    KC id (ascending)."""
    k = n_odors(resp)
    s = _kc_frame(spikes).astype(float).sum(axis=1).reindex(k.index)
    if s.isna().any():
        raise ValueError('the spike counts lack KCs of the responses')
    df = pd.DataFrame({'k': k.to_numpy(), 's': s.to_numpy(), 'id': list(k.index)})
    df = df.sort_values(['k', 's', 'id'], ascending=[False, False, True], kind='mergesort')
    return [v.item() if hasattr(v, 'item') else v for v in df['id']]


def x_order(resp_off: pd.DataFrame, spikes_off: pd.DataFrame) -> List:
    """X's order: `broad_order` of the APL-off run."""
    return broad_order(resp_off, spikes_off)


def coresponses(resp: pd.DataFrame) -> pd.Series:
    """Per KC, its co-responses: k (k - 1) / 2 at k odors."""
    k = n_odors(resp).astype(float)
    return k * (k - 1) / 2


def set_x(resp_off: pd.DataFrame, spikes_off: pd.DataFrame, share: float = X_SHARE) -> List:
    """X: the fewest KCs from the top of `x_order` whose co-responses (k (k - 1) / 2 at k odors, APL off) hold `share`
    or more of the table's (sorted ids; none where the table has no co-response)."""
    co = coresponses(resp_off)
    tot = float(co.sum())
    if not tot > 0:
        return []
    order = x_order(resp_off, spikes_off)
    cum = np.cumsum(co.reindex(order).to_numpy(dtype=float))
    n = int(np.searchsorted(cum, float(share) * tot, side='left')) + 1
    return _ids(order[:n])


def draw_matched(within: Sequence, meta: pd.DataFrame, exclude: Sequence, seed) -> Tuple[List, dict]:
    """A random draw matched to the KCs `within` in size, KC type and claw number, from the KCs of `meta` (index kc_id;
    columns kc_type, n_claws) outside `exclude`: per stratum (type, claw number) of `within`, in sorted order, numpy's
    default_rng(seed) chooses without replacement among the stratum's unused candidates in id order; a stratum short of
    candidates takes all of them and the rest from the same type at the nearest claw number (the lower first on a
    tie), as many as that claw number has, and so on. Returns (sorted ids, a record: the strata, the shortfalls and
    where they were drawn from). ValueError if a type runs out."""
    m = meta.copy()
    m.index = pd.Index(list(m.index), name='kc_id')
    w = m.reindex(list(within))
    if w['kc_type'].isna().any():
        raise ValueError('`within` has KCs that meta lacks')
    excl = set(exclude)
    cand = m[~m.index.isin(list(excl))]
    rng = np.random.default_rng(seed)
    used: set = set()
    strata = w.groupby([w['kc_type'].astype(str), w['n_claws'].astype(int)]).size()
    picked, short = [], []
    for (t, n), c in sorted(strata.items()):
        need = int(c)
        same_t = cand[cand['kc_type'].astype(str) == t]
        claw_nums = sorted(set(same_t['n_claws'].astype(int)), key=lambda x: (abs(x - n), x))
        if n not in claw_nums:
            claw_nums = [n] + claw_nums
        for nn in claw_nums:
            if need == 0:
                break
            at_nn = same_t.index[(same_t['n_claws'].astype(int) == nn).to_numpy()]
            avail = sorted(i for i in at_nn if i not in used)
            if not avail:
                continue
            k = min(need, len(avail))
            take = list(avail) if k == len(avail) else list(rng.choice(np.asarray(avail, dtype=object), k,
                                                                          replace=False))
            if nn != n:
                short.append(dict(kc_type=t, n_claws=int(n), drawn_from_n_claws=int(nn), n=int(k)))
            used.update(take)
            picked += take
            need -= k
        if need:
            raise ValueError(f'type {t!r}: {need} KCs short outside `exclude`')
    rec = dict(n=len(picked), n_strata=int(len(strata)), n_short=int(sum(s['n'] for s in short)), short=short)
    return _ids(picked), rec


def set_v(resp_on_v: pd.DataFrame, spikes_on_v: pd.DataFrame, n_size: int, min_odors: int = N_MIN_ODORS,
          cut_ratio: float = V_CUT_RATIO) -> Tuple[List, dict]:
    """V: N's rule on validation2's run (APL on); cut to `n_size`, broadest first (`broad_order` of the APL-on run),
    when it holds more than `cut_ratio` times `n_size` KCs. Returns (sorted ids, a record: the rule's size, the cut)."""
    v = set_n(resp_on_v, min_odors)
    rec = dict(n_rule=len(v), n_size=int(n_size), ratio=len(v) / n_size if n_size else float('nan'),
               cut_ratio=float(cut_ratio), cut=bool(n_size and len(v) > cut_ratio * n_size))
    if rec['cut']:
        keep = set(v)
        order = [k for k in broad_order(resp_on_v, spikes_on_v) if k in keep]
        v = _ids(order[:int(n_size)])
    rec['n'] = len(v)
    return v, rec


def ester_set(resp_off: pd.DataFrame) -> List:
    """E14's rule on megamat (part A only): KCs responding with APL off to one of FRUITY and one of SMALL."""
    r = H.abbrev_columns(_kc_frame(resp_off).astype(float))
    m = (r[list(FRUITY)].sum(axis=1) > 0) & (r[list(SMALL)].sum(axis=1) > 0)
    return _ids(r.index[m.to_numpy()])


def coresponse_share(kcs: Sequence, resp: pd.DataFrame) -> float:
    """The share of a table's co-responses (k (k - 1) / 2 per KC at k odors) that the KCs `kcs` hold."""
    co = coresponses(resp)
    tot = float(co.sum())
    return float(co[co.index.isin(list(kcs))].sum() / tot) if tot > 0 else float('nan')


# ---------------------------------------------------------------------------
# the form (pure)

def fill_values(kept: np.ndarray, m_g: np.ndarray) -> np.ndarray:
    """Per claw, its counted synapses, or m_G (E164's group mean count per claw, per claw) where it has none."""
    k = np.asarray(kept, dtype=float)
    return np.where(k > 0, k, np.asarray(m_g, dtype=float))


def count_unit(w0: np.ndarray, kept: np.ndarray, rtol: float = 1e-9) -> float:
    """The constant that takes counted synapses to the normalized weights (w0 = kept x unit, claw by claw); ValueError
    if `w0` is not proportional to `kept`."""
    w, k = np.asarray(w0, dtype=float), np.asarray(kept, dtype=float)
    unit = float(w.sum() / k.sum())
    if not np.allclose(w, k * unit, rtol=rtol, atol=0.0):
        raise ValueError('the normalized weights are not the counts times one constant')
    return unit


def oracle_weights(w0: pd.Series, kept: np.ndarray, m_g: np.ndarray, kcs: Sequence, dose: float, fill: bool = True,
                   rescale: str = RESCALE) -> pd.Series:
    """An arm's per-claw APL->KC weights before the breadth factor: the base's normalized weights `w0` (index with a
    kc_id level; `kept` the counted synapses per claw, w0 = kept x one constant), the set's claws with no counted
    synapse filled with m_G in the same unit (`fill`), the set's claws times `dose`, the table then rescaled to w0's
    sum (`rescale` 'pre_breadth_sum'; 'none', of record, leaves it, so the claws outside the set keep w0's values
    exactly). Where nothing changes (dose 1 without the fill, or an empty set) the values are w0's exactly."""
    if rescale not in RESCALES:
        raise ValueError(f'{rescale=}')
    base = w0.to_numpy(dtype=float)
    kc_of = np.asarray(w0.index.get_level_values(H.KC_ID_LEVEL))
    in_set = np.isin(kc_of, np.asarray(list(kcs), dtype=kc_of.dtype) if len(kcs) else [])
    w = base.copy()
    k = np.asarray(kept, dtype=float)
    if len(k) != len(w) or len(np.asarray(m_g)) != len(w):
        raise ValueError(f'{len(w)} weights, {len(k)} counts, {len(np.asarray(m_g))} group means')
    if fill and in_set.any():
        unit = count_unit(base, k)
        zero = in_set & (k == 0)
        w[zero] = np.asarray(m_g, dtype=float)[zero] * unit
    if float(dose) != 1.0:
        w[in_set] = w[in_set] * float(dose)
    if rescale == 'pre_breadth_sum' and not np.array_equal(w, base):
        w = w * (base.sum() / w.sum())
    return pd.Series(w, index=w0.index, name=w0.name)


# ---------------------------------------------------------------------------
# the weights on a wiring

def wiring_weights(wiring: str) -> dict:
    """A wiring's pieces for the form: 'wAPLKC0', 'wKCAPL0' (E83's normalized per-claw weights), 'kept' (E164's
    `count_tables` per claw, the same claws in the same order), 'm_g' (E164's `group_mean_per_claw`, per claw),
    'breadth' (the family's, E83's `wiring_parts`), 'claws' and 'kc' (the counts' tables)."""
    from experiments import E83_cross_wiring_fit as E83
    E164 = _e164()
    Pp = E83.wiring_parts(wiring)
    wa0, wk0 = Pp['wnorm']['wAPLKC'], Pp['wnorm']['wKCAPL']
    kc, claws = E164.count_tables(wiring)
    ids = np.asarray(wa0.index.get_level_values(H.KC_ID_LEVEL)).astype(str)
    if not np.array_equal(ids, claws['kc_id'].to_numpy().astype(str)):
        raise RuntimeError(f"{wiring}: the counts' claws are not the normalized weights' claws")
    mg = E164.group_mean_per_claw(kc, claws).reindex(claws['kc_id'].to_numpy()).to_numpy(dtype=float)
    return dict(wAPLKC0=wa0, wKCAPL0=wk0, kept=claws['kept'].to_numpy(dtype=float), m_g=mg,
                breadth=Pp['breadth'].astype(float), claws=claws, kc=kc)


def weights_of(base: str, wiring: str, kcs: Sequence, dose: float, fill: bool = True, rescale: str = RESCALE,
               parts: Optional[dict] = None) -> Tuple[pd.Series, pd.Series]:
    """A base's unscaled APL->KC and KC->APL weights (per claw) on a wiring with the oracle on `kcs` at `dose`
    (`oracle_weights`), then the base's breadth factor (E161's `weighted` at the base's exponent; exponent 0 leaves
    the values); KC->APL the family's normalized weights."""
    E161 = _e161()
    pp = parts if parts is not None else wiring_weights(wiring)
    w = oracle_weights(pp['wAPLKC0'], pp['kept'], pp['m_g'], kcs, dose, fill, rescale)
    wa = E161.weighted(w, pp['breadth'], BASES[base].apl_exp)
    return wa, pp['wKCAPL0']


def arm_weights(arm: str, dose: float, wiring: str, sets: Mapping[str, Sequence], parts: Optional[dict] = None,
                rescale: Optional[str] = None) -> Tuple[pd.Series, pd.Series]:
    """An arm's unscaled weights at a dose on a wiring (`weights_of` with the arm's base, set and form: its fill and
    its own rescale, unless `rescale` is passed, as the probes pass both forms); `sets` the base's sets on the wiring
    (the lock's)."""
    spec = ARMS[arm]
    rs = spec.rescale if rescale is None else rescale
    return weights_of(spec.base, wiring, sets[spec.set], dose, spec.fill, rs, parts)


# ---------------------------------------------------------------------------
# the bases' runs and sets

def start_of(base: str, wiring: str, panel: str):
    """A base's start on a panel and wiring: (its APL-on parameters, its saved run). F: E161's `start_point` (the
    family's saved run; the APL16 input's parameters the wiring's fit's); K: E161's saved K0 read under E161's lock
    (E161's `load_variant_run`); S: E139's saved F_inhadd1000 read. FileNotFoundError if not saved."""
    b = BASES[base]
    if panel not in b.panels:
        raise ValueError(f'base {base} has no {panel} start')
    if b.source == 'family':
        return _e161().start_point(wiring, panel)
    if b.source == 'E136:A1':
        with _family_module() as F:
            runs = F.megamat_runs('A1', [wiring], 'held')
        if not runs:
            raise FileNotFoundError(f'base {base}: no saved {panel} run on {wiring}')
        run = runs[wiring]
        return {k: float(v) for k, v in run.info['params'].items()}, run
    if b.source == 'E161:K0':
        run = _e161().load_variant_run(SimpleNamespace(arm='K0', panel=panel, wiring=wiring))
    elif b.source == 'E139:F_inhadd1000':
        from experiments import E139_normalization_ladder as E139
        run = E139.load_variant_run(SimpleNamespace(arm=E139.variant('F', b.pn_rung), panel=panel, wiring=wiring))
    else:
        raise ValueError(f'{b.source=}')
    if run is None:
        raise FileNotFoundError(f'base {base}: no saved {panel} run on {wiring}')
    return {k: float(v) for k, v in run.info['params'].items()}, run


def base_run(base: str, panel: str, wiring: str):
    """A base's saved start run (`start_of`)."""
    return start_of(base, wiring, panel)[1]


def base_kws(base: str, wiring: str, panel: str, orn: Optional[pd.DataFrame] = None) -> Optional[dict]:
    """A base's model kwargs beside the family's, through E136's A1 (which must be in its 'search' mode: its PN
    normalization's two kwargs): S's at E139's `point_z` of F at its rung; A1's at its fitted coordinates (E136's
    `fitted_z`, whose scale factors are already in its saved runs' parameters); None for F and K."""
    b = BASES[base]
    if b.pn_rung is None and b.source != 'E136:A1':
        return None
    from experiments import E134_population_baseline as B
    from experiments import E139_normalization_ladder as E139
    with _family_module() as F:
        mode = F.require_e135()['mode']
        if mode != 'search':
            raise RuntimeError(f"E135's verdict puts A1 in mode {mode!r}: base {base}'s normalization is not the one "
                               f"its saved runs were made with")
        orn = B.panel_input(panel) if orn is None else orn
        z = F.fitted_z('A1') if b.source == 'E136:A1' else E139.point_z('F', b.pn_rung)
        return dict(F.arm_kws('A1'), **F.a1_kws(wiring, panel, orn, z))


def run_tables(run, condition: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """(responses, spike counts) of a saved run's condition, indexed by KC id."""
    c = run.conditions[condition]
    return _kc_frame(c['responses']).astype(float), _kc_frame(c['spike_counts']).astype(float)


def _on_off(run) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(responses with APL on, with APL off, spike counts with APL on, with APL off) of a saved run, by KC id."""
    on, s_on = run_tables(run, 'on')
    off, s_off = run_tables(run, 'off')
    return on, off, s_on, s_off


def draw_seed(base: str, draw: str, wiring: str) -> List[int]:
    """[SET_SEED, the draw, E136's seed index of the wiring, the base's seed code]."""
    from experiments import E136_stage_population_fit as F
    return [SET_SEED, DRAWS[draw], int(F.seed_index(wiring)), int(BASES[base].seed)]


def base_sets(base: str, wiring: str, meta: Optional[pd.DataFrame] = None) -> Tuple[Dict[str, List], dict]:
    """A base's sets on a wiring (N, X, R1, R2 from its saved megamat run; V, for F only, from the family's validation2
    run cut to N's size), with a record (the draws' shortfalls, V's rule and cut, the runs' tags)."""
    E161 = _e161()
    meta = meta if meta is not None else E161.kc_meta(wiring)
    run = base_run(base, 'megamat', wiring)
    on, _ = run_tables(run, 'on')
    off, s_off = run_tables(run, 'off')
    sets = dict(N=set_n(on), X=set_x(off, s_off))
    rec = dict(run=run.tag, source=run.source)
    for d in DRAWS:
        sets[d], rec[d] = draw_matched(sets['N'], meta, sets['N'], draw_seed(base, d, wiring))
    if base == 'F':
        rv = base_run('F', 'validation2', wiring)
        von, vs = run_tables(rv, 'on')
        sets['V'], rec['V'] = set_v(von, vs, len(sets['N']))
        rec['V'].update(run=rv.tag)
    return sets, rec


# ---------------------------------------------------------------------------
# part A (no simulation)

def _e14_random_check() -> pd.DataFrame:
    """Open point 4: E14's random arms against its base, in E14's archive (data/model_outputs/E14_oracle_coresponders):
    per base model and variant, the tuned APL->KC scale, the APL-on rate, the random set's APL-on rate and the entries
    that differ from the base's run and between the two random doses."""
    d = H.shared_dir() / 'data' / 'model_outputs' / 'E14_oracle_coresponders'
    rows = []
    for base in ('claw-dynamics', 'claw-dynamics_coinc3'):
        sets_p = d / f'{base}_kc_sets.json'
        if not sets_p.exists():
            continue
        sets = json.loads(sets_p.read_text())
        runs = {}
        for v in ('base', 'random_f4', 'random_f1000', 'f4', 'f1000'):
            info = json.loads((d / f'{base}_sp0.05_{v}_info.json').read_text())
            r = pd.read_parquet(d / f'{base}_sp0.05_{v}_on_responses.parquet')
            s = pd.read_parquet(d / f'{base}_sp0.05_{v}_on_spike_counts.parquet')
            runs[v] = (info, r.to_numpy(dtype=float), s.to_numpy(dtype=float), r.index.get_level_values('kc_id'))
        for v, (info, r, s, ids) in runs.items():
            ks = sets['random'] if v.startswith('random') else sets['coresponders']
            m = np.isin(np.asarray(ids), ks)
            rb, sb = runs['base'][1], runs['base'][2]
            rows.append(dict(base_model=base, variant=v, n_set=len(ks), wAPLKC_scale=info['params'].get('wAPLKC'),
                             rate_on=info['rate_on'], set_rate_on=float(r[m].mean()), rest_rate_on=float(r[~m].mean()),
                             responses_differ_from_base=int((r != rb).sum()),
                             counts_differ_from_base=int((s != sb).sum())))
        a, b = runs['random_f4'], runs['random_f1000']
        rows.append(dict(base_model=base, variant='random_f4 vs random_f1000',
                         responses_differ_from_base=int((a[1] != b[1]).sum()),
                         counts_differ_from_base=int((a[2] != b[2]).sum()),
                         rate_on=a[0]['rate_on'] - b[0]['rate_on']))
    return pd.DataFrame(rows)


def _k0_runs_check(wirings: Sequence[str]) -> pd.DataFrame:
    """Open point 8: K0's saved runs (E161) for the four inputs on the wirings, each with its response counts against
    the family's start run's (E161's `family_counts`), its APL-off run against the family's, and E161's reads row
    (hold factors, at a bound)."""
    E161 = _e161()
    rt = E161.reads_table()
    rt = rt.set_index('tag') if len(rt) else rt
    rows = []
    for w in wirings:
        for p in PANELS:
            row = dict(wiring=w, panel=p)
            try:
                _, fam = start_of('F', w, p)
                _, k0 = start_of('K', w, p)
            except FileNotFoundError as e:
                row.update(saved=False, why=str(e))
                rows.append(row)
                continue
            fo, fn = E161.family_counts(fam)
            ko, kn = E161.family_counts(k0)
            off_same = E161._differ(k0.conditions['off']['spike_counts'], fam.conditions['off']['spike_counts'])
            row.update(saved=True, k0_tag=k0.tag, family_tag=fam.tag, family_off=fo, family_on=fn, k0_off=ko,
                       k0_on=kn, counts_equal=bool(fo == ko and fn == kn), off_counts_differ=int(off_same))
            tag = E161.read_tag('K0', p, w)
            if len(rt) and tag in rt.index:
                r = rt.loc[tag]
                row.update(thr_factor=float(r.thr_factor), apl_factor=float(r.apl_factor),
                           at_bound=bool(str(r.at_bound_thr) in ('True', '1') or str(r.at_bound_apl) in ('True', '1')))
            rows.append(row)
    return pd.DataFrame(rows)


def _type_shares(ids: Sequence, meta: pd.DataFrame) -> Dict[str, float]:
    t = meta['kc_type'].reindex(list(ids)).astype(str)
    return {f'type_{k}': float(v) for k, v in t.value_counts(normalize=True).sort_index().items()}


def _lead_glomeruli(lead: pd.Series, ids: Sequence, top: int = 3) -> str:
    """The set's `top` lead glomeruli (E160's: the glomerulus of a KC's claw with the largest summed drive with APL on)
    as 'glomerulus share_in_set/share_overall' joined by '; '."""
    all_ = lead.astype(str).value_counts(normalize=True)
    s = lead.reindex(list(ids)).astype(str).value_counts(normalize=True)
    return '; '.join(f'{g} {v:.2f}/{all_.get(g, 0.0):.2f}' for g, v in s.head(top).items())


def _set_row(base: str, wiring: str, name: str, ids: Sequence, ctx: Mapping) -> dict:
    """Part A's row of one set on one wiring (see `part_a`)."""
    from experiments import E160_coresponders as E160
    meta, kc_w, lead = ctx['meta'], ctx['kc_w'], ctx['lead'][base]
    ids = list(ids)
    m = meta.index.isin(ids)
    row = dict(base=base, wiring=wiring, set=name, n_kcs=len(ids), share_kcs=len(ids) / len(meta),
               **_type_shares(ids, meta),
               n_claws_mean=float(meta['n_claws'].reindex(ids).mean()) if ids else np.nan,
               n_claws_mean_all=float(meta['n_claws'].mean()),
               lead_glomeruli=_lead_glomeruli(lead, ids) if ids else '')
    for c in ('w_pre', 'w_F', 'zero_claws', 'claws'):
        row[f'share_{c}'] = float(kc_w[c][m].sum() / kc_w[c].sum())
    row['zero_claw_share_in_set'] = float(kc_w['zero_claws'][m].sum() / kc_w['claws'][m].sum()) if ids else np.nan
    row['kcs_no_counted_synapse'] = int((kc_w['c'][m] == 0).sum())
    for b, t in ctx['tables'].items():
        on, off, s_on, s_off = t
        k_on, k_off = n_odors(on), n_odors(off)
        row[f'co_share_{b}_on'] = coresponse_share(ids, on)
        row[f'co_share_{b}_off'] = coresponse_share(ids, off)
        kon = k_on.reindex(ids)
        row[f'silent_on_{b}'] = float((kon == 0).mean()) if ids else np.nan
        row[f'odors_on_{b}'] = float(kon.mean()) if ids else np.nan
        row[f'odors_on_responders_{b}'] = float(kon[kon > 0].mean()) if (kon > 0).any() else np.nan
        row[f'odors_off_{b}'] = float(k_off.reindex(ids).mean()) if ids else np.nan
        rest = on[~on.index.isin(ids)]
        row[f'rest_coresponse_raw_{b}_on'] = E160.co_response(rest.to_numpy(dtype=float))
    return row


def table_bound(run, wiring: str, sets: Mapping[str, Sequence], fs: Mapping, ref, guard: Optional[float] = None
                ) -> List[dict]:
    """Part O's table bound (E160's part O, ruling 14) of each set on a base's saved megamat soma table by the reading
    of record (APL on): the whole set silenced with the response rate held (of record) and at the criterion of record
    (unheld, beside), every view read again; and part O's own path beside (the set's KCs removed one by one in a seeded
    random order until the co-response is the flies' mean, E160's `_run_removal`, held). `guard`: E134's saved soma
    strength error of the run, which the table must return within E160's IDENTITY_TOL (part O's guard)."""
    from experiments import E160_coresponders as E160
    pop = E160.model_population(run, CO_READING, wiring)
    Vdf = pop.values
    V = Vdf.to_numpy(dtype=float)
    c0 = fs['crits'][E160.RECORD]
    R0 = V > c0
    k0 = int(R0.sum())
    se0 = E160._strength_error(V, R0, Vdf, ref)
    if guard is not None and not abs(se0 - guard) <= E160.IDENTITY_TOL:
        raise RuntimeError(f"part O's guard: {wiring} strength error {se0} differs from E134's {guard}")
    base = dict(wiring=wiring, k0=k0, rate0=float(R0.mean()), co0=E160.co_response(R0.astype(float)),
                strength0=se0, level0=E160.level_who(R0.astype(float)), guard=guard)
    ids = np.asarray(Vdf.index.get_level_values('kc_id'))
    pos = {k: i for i, k in enumerate(ids)}
    od = Vdf.shape[1]
    rows = []
    for name, kcs in sets.items():
        kcs = [k for k in kcs if k in pos]
        mask = np.zeros(V.shape, dtype=bool)
        mask[[pos[k] for k in kcs], :] = True
        for held in (True, False):
            if held:
                c, R_ = E160.held_criterion(V, mask, k0)
            else:
                c, R_ = c0, (V > c0) & ~mask
            Vs = np.where(mask, c, V)
            st = E160._o_table_stats(Vs, R_, c, Vdf, ref, fs)
            rows.append(dict(set=name, form='whole set', reading='held' if held else 'unheld', of_record=held,
                             n_kcs_removed=len(kcs), **base, **st,
                             strength_rise=st['strength_error'] - se0, co_change=st['co_response'] - base['co0'],
                             matched_co=E160._o_matched(V, mask, fs)))
        rng = np.random.default_rng([E160.SEED, E160.seed_index(wiring), len(kcs)])
        order = list(rng.permutation(np.asarray(kcs, dtype=object))) if kcs else []
        entries = {k: (np.full(od, pos[k]), np.arange(od)) for k in kcs}
        if order:
            r = E160._run_removal(V, order, entries, k0, c0, fs, Vdf, ref, True)
            rows.append(dict(set=name, form="part O's path", reading='held', of_record=False, **base,
                             **{k: v for k, v in r.items()}, strength_rise=r['strength_error'] - se0,
                             co_change=r['co_response'] - base['co0']))
    return rows


def _weights_rows(wiring: str, base: str, sets: Mapping[str, Sequence], parts: dict) -> List[dict]:
    """Open point 3: per arm of the base and dose (with the arm's own form, 'rescale'), in both forms, with the rescale
    ('pre_breadth_sum', F-Nsum's) and without ('none', of record), after the base's breadth factor: the summed APL->KC
    weight over the base's ('sum_ratio'), the set's share of it, and the rest's (the KCs outside the set) summed
    weight over the base's ('rest_ratio'). Beside, two guides to the hold's tied factor (the inhibition on a KC goes
    with the factor squared, APL->KC times APL's input, while APL's output to the boutons goes with the factor once):
    'factor_sum' = sum_ratio ** -0.5, the factor that keeps the summed inhibition (the planner's reading: "the factor
    will fall far below 1"), and 'factor_rest' = rest_ratio ** -0.5, the factor that gives the rest its base
    inhibition again at APL's base input (the reading when the set is silenced and the rest carries the held
    responses). The two forms differ only by a constant on APL->KC (the rescale's, 'constant'),
    so at the same inhibition of the KCs the rescaled form's factor, and with it APL's activity and its inhibition at
    the boutons, is constant ** -0.5 times the other's. Neither guide is the hold: the first reads settle it."""
    E161 = _e161()
    w0 = E161.weighted(parts['wAPLKC0'], parts['breadth'], BASES[base].apl_exp)
    tot0 = float(w0.sum())
    kc_of = np.asarray(parts['wAPLKC0'].index.get_level_values(H.KC_ID_LEVEL))
    rows = []
    for arm, spec in ARMS.items():
        if spec.base != base or spec.set not in sets:
            continue
        m = np.isin(kc_of, sets[spec.set])
        rest0 = float(w0.to_numpy()[~m].sum())
        for d in spec.doses:
            row = dict(wiring=wiring, base=base, arm=arm, dose=float(d), fill=spec.fill, rescale=spec.rescale,
                       n_kcs=len(sets[spec.set]),
                       zero_claws_filled=int((m & (parts['kept'] == 0)).sum()) if spec.fill else 0,
                       set_share_base=float(w0.to_numpy()[m].sum() / tot0))
            for rs in RESCALES:
                wa, _ = weights_of(base, wiring, sets[spec.set], d, spec.fill, rs, parts)
                v = wa.to_numpy(dtype=float)
                ratio, rest = float(v.sum()) / tot0, float(v[~m].sum()) / rest0
                row.update({f'sum_ratio_{rs}': ratio, f'set_share_{rs}': float(v[m].sum() / v.sum()),
                            f'rest_ratio_{rs}': rest, f'factor_sum_{rs}': ratio ** -0.5,
                            f'factor_rest_{rs}': rest ** -0.5,
                            f'factor_rest_inside_{rs}': bool(APL_BRACKET[0] <= rest ** -0.5 <= APL_BRACKET[1])})
            pre = oracle_weights(parts['wAPLKC0'], parts['kept'], parts['m_g'], sets[spec.set], d, spec.fill, 'none')
            row['constant'] = float(parts['wAPLKC0'].sum() / pre.sum())
            rows.append(row)
    return rows


def _probes(sets_tab: pd.DataFrame, overlaps: pd.DataFrame, extra: pd.DataFrame) -> pd.DataFrame:
    """The planner's probe table and bullets (the entry's 'set' table) from part A's tables: mean (min to max) over the
    wirings, beside the planner's numbers."""
    def mmm(x) -> str:
        x = pd.Series(x).dropna()
        return f'{x.mean():.3g} ({x.min():.3g} to {x.max():.3g})' if len(x) else '-'
    S = sets_tab.set_index(['base', 'set'])
    rows = []

    def add(what, mine, planner):
        rows.append(dict(probe=what, part_a=mine, planner=planner))
    for (b, s), lab, pl in ((('F', 'N'), 'N on the family: KCs', '284 (273 to 300), 16 %'),
                            (('K', 'N'), 'N on K0: KCs', '287 (271 to 302)'),
                            (('F', 'X'), 'X: KCs', '133 (120 to 152), 7.6 %'),
                            (('F', 'ester'), "E14's ester rule on megamat: KCs", '344 (321 to 395), 20 %')):
        x = S.loc[(b, s)]
        add(lab, f"{mmm(x.n_kcs)}, {100 * x.share_kcs.mean():.1f} %", pl)
    for (b, s), lab, pf, pk in ((('F', 'N'), 'N on the family', '0.92 (0.91 to 0.94)', '-'),
                                (('K', 'N'), 'N on K0', '-', '0.95'),
                                (('F', 'X'), 'X', '0.28 (0.20 to 0.37)', '0.54 (0.52 to 0.56)'),
                                (('F', 'ester'), "E14's ester rule", '0.57', '0.80')):
        x = S.loc[(b, s)]
        add(f"{lab}: share of the family's co-responses with APL on", mmm(x.co_share_F_on), pf)
        add(f"{lab}: share of K0's co-responses with APL on", mmm(x.co_share_K_on), pk)
    x = S.loc[('F', 'X')]
    for b, lab, pl in (('F', 'the family', '0.41; 3.6'), ('K', 'K0', '0.04; 7.3')):
        add(f"X under {lab}: silent with APL on; odors with APL on (over the set; over its responders)",
            f"{mmm(x[f'silent_on_{b}'])}; {mmm(x[f'odors_on_{b}'])}; {mmm(x[f'odors_on_responders_{b}'])}", pl)
    x = S.loc[('F', 'N')]
    add("the family's N: odors with APL on; with APL off", f"{mmm(x.odors_on_F)}; {mmm(x.odors_off_F)}", '6.3; 7.0')
    ov = overlaps[(overlaps.a == 'F:N') & (overlaps.b == 'K:N')]
    add("KCs in both bases' N", mmm(ov.n_both), 'about 152')
    add("K0's APL-off megamat run equals the family's, count for count (wirings)",
        f"{int(extra.k0_off_same.sum())} of {len(extra)}", 'yes')
    for s in ('N', 'X', 'ester', 'R1', 'R2'):
        x = S.loc[('F', s)]
        add(f"the family with {s} taken out (rate not held): the rest's co-response on raw counts",
            mmm(x.rest_coresponse_raw_F_on), '2.92 to 3.18 over N, X and the ester rule')
    add("the family's co-response on raw counts with APL on", mmm(extra.co_raw_F_on), '3.03')
    add("X's rule on the family's APL16 run: KCs; in megamat's X",
        f"{mmm(extra.x_apl16_n)}; {mmm(extra.x_apl16_in_megamat_x)}", '100; 84 (the hemibrain)')
    return pd.DataFrame(rows)


def part_a(wirings: Optional[Sequence[str]] = None, bound: bool = True, log=print) -> dict:
    """Part A, no simulation, on the eight wirings (or `wirings`), from the bases' saved runs and the counts:
    - part_a_sets.csv: per base (F, K, S), wiring and set (N, X, R1, R2, V; beside N_rec, N by E160's reading of record,
      and ester, E14's rule on megamat), its size, type mix, mean claw number, lead glomeruli (E160's `kc_classes` on
      the base's run), its shares of the APL->KC weight before the breadth factor ('w_pre') and after the family's
      ('w_F'), of the zero-count claws and of the claws, its own share of zero-count claws, its shares of each base's
      co-responses with APL on and off, its silent share, odors with APL on and off under each base, and the rest's
      co-response on raw counts with the set taken out (rate not held);
    - part_a_overlaps.csv: per wiring, every pair of sets (base:set), the KCs in both and their share of each;
    - part_a_table_bound.csv: part O's table bound per base, wiring and set (`table_bound`; F's guard against E134);
    - part_a_weights.csv: open point 3 (`_weights_rows`);
    - part_a_k0_runs.csv (open point 8), part_a_e14_random.csv (open point 4), part_a_v.csv (V's rule and cut),
      part_a_draws.csv (the draws' shortfalls), part_a_probes.csv (the planner's probes, `_probes`);
    - part_a.json (the means over the wirings) and provenance_part_a.json."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    from kcq import population_fit as P
    E161 = _e161()
    t0 = time.time()
    wirings = tuple(wirings) if wirings is not None else tuple(F.WIRINGS)
    set_rows, ov_rows, bound_rows, w_rows, v_rows, draw_rows, extra_rows, runs_used = [], [], [], [], [], [], [], {}
    if bound:
        E160._require_all()
        fs = E160.fly_side(CO_READING)
        od = E160.reading_odors(CO_READING)
        fp, _ = B.fly_side_read(E160._population(CO_READING))
        ref = P.fly_reference(fp, od, B.breadth_edges(len(od)))
        saved = pd.read_csv(H.shared_dir() / 'results' / E160.E134_RESULTS / 'score_scores.csv')
        saved = saved[(saved.group == 'megamat_held') & (saved.stage == 'kc_soma') & (saved.reading == 'curve_noise')
                      & (saved.model == 'C2')].set_index('wiring')
    for w in wirings:
        meta = E161.kc_meta(w)
        parts = wiring_weights(w)
        claws = parts['claws']
        kc_of = claws['kc_id'].to_numpy()
        wF = E161.weighted(parts['wAPLKC0'], parts['breadth'], FAMILY_EXP)
        kc_w = pd.DataFrame({'w_pre': parts['wAPLKC0'].to_numpy(dtype=float), 'w_F': wF.to_numpy(dtype=float),
                             'zero_claws': (parts['kept'] == 0).astype(float), 'claws': 1.0,
                             'c': parts['kept']}).groupby(kc_of).sum().reindex(meta.index)
        runs = {b: base_run(b, 'megamat', w) for b in BASES if 'megamat' in BASES[b].panels}
        for b, r in runs.items():
            runs_used[f'{b}_megamat_{w}'] = dict(tag=r.tag, source=r.source, files=r.files)
        tables = {b: _on_off(r) for b, r in runs.items()}
        od_run = list(H.abbrev_columns(tables['F'][0]).columns)
        lead = {b: E160.kc_classes(r, od_run, H.abbrev_columns(tables[b][0]))['lead_glomerulus']
                for b, r in runs.items()}
        ctx = dict(meta=meta, kc_w=kc_w, lead=lead, tables=tables)
        all_sets: Dict[str, List] = {}
        for b in runs:
            sets, rec = base_sets(b, w, meta)
            for d in DRAWS:
                draw_rows.append(dict(base=b, wiring=w, draw=d, **{k: v for k, v in rec[d].items() if k != 'short'},
                                      short=json.dumps(rec[d]['short'])))
            if 'V' in rec:
                v_rows.append(dict(wiring=w, **rec['V']))
            pop = E160.model_population(runs[b], CO_READING, w)
            rr = pop.responds.astype(float)
            rr.index = pd.Index(np.asarray(rr.index.get_level_values('kc_id')), name='kc_id')
            sets['N_rec'] = set_n(rr)
            sets['ester'] = ester_set(tables[b][1])
            for name, ids in sets.items():
                set_rows.append(_set_row(b, w, name, ids, ctx))
                all_sets[f'{b}:{name}'] = ids
            w_rows += _weights_rows(w, b, sets, parts)
            if bound:
                g = float(saved.loc[w, 'view_strength']) if b == 'F' else None
                for r in table_bound(runs[b], w, sets, fs, ref, guard=g):
                    bound_rows.append(dict(base=b, **r))
        names = list(all_sets)
        for i, a in enumerate(names):
            for bb in names[i + 1:]:
                sa, sb = set(all_sets[a]), set(all_sets[bb])
                n = len(sa & sb)
                ov_rows.append(dict(wiring=w, a=a, b=bb, n_a=len(sa), n_b=len(sb), n_both=n,
                                    share_of_a=n / len(sa) if sa else np.nan, share_of_b=n / len(sb) if sb else np.nan))
        fam_off = runs['F'].conditions['off']['spike_counts']
        a16 = base_run('F', 'apl16', w)
        a_off, a_soff = run_tables(a16, 'off')
        x16 = set_x(a_off, a_soff)
        extra_rows.append(dict(
            wiring=w, k0_off_same=bool(E161._differ(runs['K'].conditions['off']['spike_counts'], fam_off) == 0),
            co_raw_F_on=E160.co_response(tables['F'][0].to_numpy(dtype=float)),
            co_raw_K_on=E160.co_response(tables['K'][0].to_numpy(dtype=float)),
            co_raw_F_off=E160.co_response(tables['F'][1].to_numpy(dtype=float)),
            x_apl16_n=len(x16), x_apl16_in_megamat_x=len(set(x16) & set(all_sets['F:X'])),
            n_kcs=len(meta), apl16_run=a16.tag))
        log(f'E171 part A {w}: {time.time() - t0:.0f} s')
        gc.collect()
    sets_tab, ov, extra = pd.DataFrame(set_rows), pd.DataFrame(ov_rows), pd.DataFrame(extra_rows)
    k0 = _k0_runs_check(wirings)
    e14 = _e14_random_check()
    probes = _probes(sets_tab, ov, extra)
    tabs = {'part_a_sets.csv': sets_tab, 'part_a_overlaps.csv': ov, 'part_a_weights.csv': pd.DataFrame(w_rows),
            'part_a_k0_runs.csv': k0, 'part_a_e14_random.csv': e14, 'part_a_v.csv': pd.DataFrame(v_rows),
            'part_a_draws.csv': pd.DataFrame(draw_rows), 'part_a_extra.csv': extra, 'part_a_probes.csv': probes}
    if bound:
        tabs['part_a_table_bound.csv'] = pd.DataFrame(bound_rows)
    outs = {}
    for name, df in tabs.items():
        p = _write_csv(df, name)
        outs[name] = dict(rows=int(len(df)), sha256=_sha256_file(p))
    num = sets_tab.select_dtypes('number').columns
    summary = dict(
        wirings=list(wirings),
        sets=json.loads(sets_tab.groupby(['base', 'set'])[list(num)].mean().reset_index().to_json(orient='records')),
        k0_runs=dict(saved=int(k0.saved.sum()) if 'saved' in k0 else 0, of=int(len(k0)),
                     counts_equal=int(k0.counts_equal.fillna(False).astype(bool).sum()) if 'counts_equal' in k0 else 0,
                     off_counts_differ_max=int(k0.off_counts_differ.max()) if 'off_counts_differ' in k0 else None),
        weights=json.loads(pd.DataFrame(w_rows).groupby(['arm', 'dose'])[
            ['set_share_base', 'constant'] + [f'{c}_{rs}' for rs in RESCALES for c in
                                              ('sum_ratio', 'rest_ratio', 'factor_sum', 'factor_rest')]]
            .mean().reset_index().to_json(orient='records')),
        time=_now(), host=_host(), seconds=round(time.time() - t0, 1))
    if bound:
        bt = pd.DataFrame(bound_rows)
        bt = bt[bt.form == 'whole set']
        summary['table_bound'] = json.loads(bt.groupby(['base', 'set', 'reading'])[
            ['n_kcs_removed', 'co_response', 'co_change', 'strength_rise', 'rate', 'matched_co']].mean()
            .reset_index().to_json(orient='records'))
    _write_json(out_dir() / 'part_a.json', summary)
    _write_json(out_dir() / 'provenance_part_a.json',
                dict(part='a', script=SCRIPT, entry=ENTRY, outputs=outs, runs=runs_used, **_commits(),
                     e160_lock_sha256=_sha256_file(E160.LOCK_COPY), time=_now(), host=_host(),
                     seconds=round(time.time() - t0, 1)))
    return dict(tables=tabs, summary=summary)


# ---------------------------------------------------------------------------
# the model of an arm, its hold and its read (E161's and E164's path)

def build_with(base: str, wiring: str, panel: str, params: Mapping[str, float], wa: pd.Series, wk: pd.Series):
    """A base's model on a wiring and a panel's input at `params` (E134's `build_family`, with S's PN normalization,
    `base_kws`), its unscaled APL->KC and KC->APL weights then set in place (as E161's `build_arm` sets them)."""
    from experiments import E134_population_baseline as B
    built = B.build_family(wiring, panel, dict(params), extra_kws=base_kws(base, wiring, panel))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    for name, w in (('wAPLKC_unscaled', wa), ('wKCAPL_unscaled', wk)):
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
    built.info.update(base=base, e171_weights_sha256=dict(wAPLKC=_sha(wa.to_numpy()), wKCAPL=_sha(wk.to_numpy())))
    return built


def hold_and_run(base: str, wiring: str, panel: str, wa: pd.Series, wk: pd.Series, label: str) -> dict:
    """A base's model with weights `wa`, `wk`, from its start (`start_of`), both rates held at the start run's own
    response counts (E161's `family_counts` and `hold_arm`: E139's hold), both conditions run with every stage saved
    (E134's `run_stages`, which must give the hold's outputs exactly). Returns dict(out, hold, params, params_off,
    targets, read_targets, built, start_run, start_params, thresholds, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    with _family_module() as F:
        lock = R.require_lock()
        p0, start = start_of(base, wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = build_with(base, wiring, panel, p0, wa, wk)
    if len(wa.index.get_level_values(H.KC_ID_LEVEL).unique()) * orn.shape[1] != size:
        raise RuntimeError(f"{label}: the start run has {size} entries")
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=thr, seconds=round(time.time() - t0, 1),
                peak_rss_gb=_peak_rss_gb())


def run_read(arm: str, dose: float, wiring: str, panel: str, sets: Optional[Mapping[str, Sequence]] = None,
             label: str = 'E171') -> dict:
    """One read without claiming or saving: the arm's weights at the dose (`arm_weights`, with `sets` the base's sets
    on the wiring, default the committed lock's) through `hold_and_run`; adds 'wa', 'wk' and 'sets'."""
    spec = ARMS[arm]
    tag = read_tag(arm, dose, panel, wiring)
    if sets is None:
        sets = require_lock()['sets'][spec.base][wiring]
    wa, wk = arm_weights(arm, dose, wiring, sets)
    rr = hold_and_run(spec.base, wiring, panel, wa, wk, label=f'{label} {tag}')
    rr.update(wa=wa, wk=wk, sets=sets)
    return rr


def probe_hold(arm: str, dose: float, wiring: str, panel: str = 'megamat', rescales: Sequence[str] = RESCALES,
               write: bool = True) -> dict:
    """Open point 3's check, a model run outside the reads (no lock, nothing saved as a read): the arm at `dose` on one
    wiring and panel, held once per form in `rescales` (`hold_and_run` with the base's sets from `base_sets`); per
    form, the hold's two factors, whether either is at its bracket, its simulations, the response rates, the set's
    and the rest's APL-on response rates. Written to probe_hold_<tag>.json with `write`."""
    spec = ARMS[arm]
    tag = read_tag(arm, dose, panel, wiring)
    sets, _ = base_sets(spec.base, wiring)
    rec = dict(tag=tag, arm=arm, dose=float(dose), wiring=wiring, panel=panel, n_set=len(sets[spec.set]),
               host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), forms={}, **_commits())
    for rs in rescales:
        wa, wk = arm_weights(arm, dose, wiring, sets, rescale=rs)
        rr = hold_and_run(spec.base, wiring, panel, wa, wk, label=f'E171 probe {tag} {rs}')
        h = rr['hold']
        on = _kc_frame(rr['out']['on']['responses']).to_numpy(dtype=float) > 0.5
        m = np.isin(np.asarray(_kc_frame(rr['out']['on']['responses']).index), sets[spec.set])
        rec['forms'][rs] = dict(
            thr_factor=float(h['thr_factor']), apl_factor=float(h['apl_factor']), at_bound_thr=bool(h['at_bound_thr']),
            at_bound_apl=bool(h['at_bound_apl']), n_sims=int(h['n_sims']), targets=[int(x) for x in rr['targets'][:2]],
            rate_on=float(on.mean()), set_rate_on=float(on[m].mean()), rest_rate_on=float(on[~m].mean()),
            params={k: float(v) for k, v in rr['params'].items()}, seconds=rr['seconds'],
            peak_rss_gb=rr['peak_rss_gb'])
        print(f"E171 probe {tag} {rs}: hold x{h['thr_factor']:.4g} / x{h['apl_factor']:.4g} (at bound "
              f"{h['at_bound_thr']} / {h['at_bound_apl']}) in {h['n_sims']} simulations, {rr['seconds']:.0f} s",
              flush=True)
        del rr
        gc.collect()
    if write:
        _write_json(out_dir() / f'probe_hold_{tag}.json', rec)
    return rec


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def identity_on(wiring: str, panels: Sequence[str] = PANELS, bases: Optional[Sequence[str]] = None,
                write: bool = True) -> dict:
    """Part I on one wiring: each base (default every base in BASES) through the arms' path at dose 1 without the fill
    (`weights_of` with no set) on each of `panels` it has (S and A1: megamat), against its saved run: 0 differing spike
    counts and responses with APL on and off, both holds at factor 1; beside, the weights at dose 1 are the base's own
    exactly (no simulation). A check that raises is recorded (exact False). Written to identity_<wiring>.json with
    `write`."""
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    bases = tuple(BASES) if bases is None else tuple(bases)
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               hold_form=E161.HOLD_FORM, rescale=RESCALE, runs={}, errors={}, **_commits())
    parts = wiring_weights(wiring)
    for b in bases:
        wa, wk = weights_of(b, wiring, [], IDENTITY_DOSE, fill=False, parts=parts)
        own = E161.weighted(parts['wAPLKC0'], parts['breadth'], BASES[b].apl_exp)
        rec[f'{b}_weights_are_base'] = bool(np.array_equal(wa.to_numpy(), own.to_numpy())
                                            and np.array_equal(wk.to_numpy(), parts['wKCAPL0'].to_numpy()))
        for p in panels:
            if p not in BASES[b].panels:
                continue
            key = f'{b}_{p}'
            try:
                rr = hold_and_run(b, wiring, p, wa, wk, label=f'E171 identity {key}_{wiring}')
            except (RuntimeError, ValueError, FileNotFoundError) as e:
                rec['errors'][key] = str(e)
                continue
            start, hold = rr['start_run'], rr['hold']
            r = dict(start_run=start.tag, start_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
                     read_targets=[int(x) for x in rr['read_targets'][:2]], thr_factor=float(hold['thr_factor']),
                     apl_factor=float(hold['apl_factor']), hold_n_sims=int(hold['n_sims']),
                     differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                             for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                     params_equal_start=rr['params'] == rr['start_params'], seconds=rr['seconds'],
                     peak_rss_gb=rr['peak_rss_gb'])
            r['exact'] = bool(r['thr_factor'] == 1.0 and r['apl_factor'] == 1.0
                              and all(v == 0 for v in r['differ'].values()))
            rec['runs'][key] = r
            print(f"E171 identity {wiring} {key}: exact {r['exact']}, hold x{r['thr_factor']:.6g} / "
                  f"x{r['apl_factor']:.6g} in {r['hold_n_sims']} simulations, {r['seconds']:.0f} s", flush=True)
            del rr
            gc.collect()
    want = [f'{b}_{p}' for b in bases for p in panels if p in BASES[b].panels]
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = bool(not rec['errors'] and all(rec[f'{b}_weights_are_base'] for b in bases)
                        and all(k in rec['runs'] and rec['runs'][k]['exact'] for k in want))
    if write:
        _write_json(identity_path(wiring), rec)
    return rec


def identity_state(wiring: str) -> str:
    """'exact', 'failed' or 'missing': identity_<wiring>.json of the wiring that gates it (IDENTITY_WIRINGS: the
    hemibrain's for every wiring, the entry's one wiring per panel)."""
    rec = _read_json(identity_path(IDENTITY_WIRINGS[0]))
    if not rec:
        return 'missing'
    return 'exact' if rec.get('exact') is True else 'failed'


# ---------------------------------------------------------------------------
# the reads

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


def factors_table(arm: str, wiring: str, rr: Mapping) -> pd.DataFrame:
    """Per KC of the model: kc_type, n_claws, in_set, the counts (c, zero claws), the summed weights from APL after the
    form and the base's, to APL, the breadth and the threshold after the hold."""
    E161 = _e161()
    spec = ARMS[arm]
    meta = E161.kc_meta(wiring)
    parts = wiring_weights(wiring)
    kc_of = parts['claws']['kc_id'].to_numpy()
    own = E161.weighted(parts['wAPLKC0'], parts['breadth'], BASES[spec.base].apl_exp)
    g = pd.DataFrame({'c': parts['kept'], 'zero_claws': (parts['kept'] == 0).astype(float),
                      'wAPLKC_kc': rr['wa'].to_numpy(dtype=float), 'wAPLKC_kc_base': own.to_numpy(dtype=float),
                      'wKCAPL_kc': rr['wk'].to_numpy(dtype=float)}).groupby(kc_of).sum().reindex(meta.index)
    tab = meta.join(g)
    tab['in_set'] = tab.index.isin(list(rr['sets'][spec.set]))
    tab['breadth'] = parts['breadth'].reindex(meta.index).to_numpy()
    tab['threshold'] = rr['thresholds'] if len(rr['thresholds']) == len(tab) else np.nan
    return tab


def save_read(arm: str, dose: float, wiring: str, panel: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet beside (`factors_table`),
    its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance) in provenance_read_<host>_<lane>.json.
    Returns the row."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161 = _e161()
    tag = read_tag(arm, dose, panel, wiring)
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    spec = ARMS[arm]
    tab = factors_table(arm, wiring, rr)
    info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, dose=float(dose), base=spec.base,
                spec=asdict(spec), params=p, params_off=poff, start_params=rr['start_params'],
                start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM, rescale=spec.rescale,
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                **{k: v for k, v in built.info.items() if str(k).startswith('e171_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
    row = dict(tag=tag, arm=arm, dose=float(dose), base=spec.base, set=spec.set, role=spec.role, fill=spec.fill,
               panel=panel, wiring=wiring, hold_form=E161.HOLD_FORM, rescale=spec.rescale,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max()),
                    **{f'rate_{c}_{t}': v for t, v in _rates_by_type(resp).items()}})
    inset = tab['in_set'].to_numpy()
    on = _kc_frame(out['on']['responses']).reindex(tab.index).to_numpy(dtype=float) > 0.5
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'], n_set=int(inset.sum()),
               set_rate_on=float(on[inset].mean()) if inset.any() else np.nan,
               rest_rate_on=float(on[~inset].mean()),
               set_weight_share=float(tab.wAPLKC_kc[inset].sum() / tab.wAPLKC_kc.sum()),
               set_weight_share_base=float(tab.wAPLKC_kc_base[inset].sum() / tab.wAPLKC_kc_base.sum()),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               weights_sha256=_sha(rr['wa'].to_numpy()), kcapl_sha256=_sha(rr['wk'].to_numpy()),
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


def read(arm: str, dose: float, wiring: str, panel: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed elsewhere;
    released on failure): `run_read`, then `save_read`. RuntimeError before any claim while the lock is not committed
    or the identity is not exact."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, dose, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    st = identity_state(wiring)
    if st != 'exact':
        raise RuntimeError(f'{tag}: the identity on {IDENTITY_WIRINGS[0]} is {st}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E171 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, dose, wiring, panel, lock['sets'][ARMS[arm].base][wiring])
        row = save_read(arm, dose, wiring, panel, rr, lane, lock)
        print(f"E171 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def wirings_of(which: str) -> Tuple[str, ...]:
    """'T', 'S', 'all' (T first) or a comma-separated list of wiring labels (E136's)."""
    from experiments import E136_stage_population_fit as F
    named = {'T': F.T_WIRINGS, 'S': F.S_WIRINGS, 'all': tuple(F.T_WIRINGS) + tuple(F.S_WIRINGS)}
    if which in named:
        return tuple(named[which])
    ws = tuple(which.split(','))
    bad = [w for w in ws if w not in F.WIRINGS]
    if bad:
        raise ValueError(f'unknown wirings {bad}')
    return ws


def parse_indices(specs: Sequence[str], n: int) -> List[int]:
    """Read indices from '<i>' and '<i>-<j>' (inclusive) specs, each in [0, n), in the order given without repeats
    (E167's)."""
    out: List[int] = []
    for s in specs:
        a, sep, b = str(s).partition('-')
        lo, hi = int(a), int(b) if sep else int(a)
        if not (0 <= lo <= hi < n):
            raise ValueError(f'read index {s!r} outside 0 to {n - 1}')
        out += list(range(lo, hi + 1))
    return list(dict.fromkeys(out))


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and read count are the code's (`planned_reads()`, which `--index` counts)."""
    code = json.loads(json.dumps({a: asdict(s) for a, s in ARMS.items()}, default=_json_default))
    if lock.get('arms') != code or lock.get('n_reads') != len(planned_reads()):
        raise RuntimeError("the lock's arms or read count are not the code's")


def part_read(lane: str, arms: Optional[Sequence[str]] = None, wirings: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, indices: Optional[Sequence[str]] = None) -> None:
    """A lane of reads: those of `arms` (default every arm) on `wirings` (default the eight) in a forward lane's order
    (`planned_reads`), or those of `planned_reads()` at `indices` ('<i>' or '<i>-<j>', 0 to 503), reversed with
    `reverse`, skipping what is done or claimed elsewhere; refuses before the committed lock (with the code's arms) and
    an exact identity."""
    lock = require_lock()
    _same_arms(lock)
    st = identity_state(IDENTITY_WIRINGS[0])
    if st != 'exact':
        raise RuntimeError(f'the identity on {IDENTITY_WIRINGS[0]} is {st}: no read runs (outcome (z) if failed)')
    if indices:
        if arms is not None or wirings is not None:
            raise ValueError('--index reads planned_reads() of every arm and wiring: no --arms or --wirings with it')
        allr = planned_reads()
        jobs = [allr[i] for i in parse_indices(indices, len(allr))]
    else:
        jobs = planned_reads(arms, wirings)
    for a, d, p, w in (jobs[::-1] if reverse else jobs):
        read(a, d, w, p, lane, reclaim, set(reads_table().tag))


# ---------------------------------------------------------------------------
# the lock (written once Tom has answered on A1; open point 1)

CLASSES: Dict[str, str] = {
    'on_the_gate': ("E139's classes as E161 to E164 read them ('holds', 'megamat only', 'one stage at another's cost', "
                    "'strength at another view's cost', 'does not improve'), against the arm's base on the same "
                    "wirings and flies; no class outside a realism band or at a bound of the hold"),
    'moves_toward_the_flies': ("the absolute co-response error at megamat's somata (E160's one-fly units, reading of "
                               "record) falls by more than the base's spread over wirings (the family's 0.64 at the "
                               "criterion of record, 0.74 at matched response rates) on six of eight wirings "
                               "(E161's class)"),
    'reaches_the_flies': "that error is 1.48 or less on six of eight wirings at both criteria (E160's 'inside')",
    'overshoots': ("the co-response is below the flies' by more than the most atypical fly's distance, at megamat or "
                   "at the APL16 panel"),
    'free_on_the_gate': ("neither the megamat stage error, nor a stage's, nor a held-out panel's strength error rises "
                         "by more than its bar (E161's class)"),
    'the_price': ("at the weakest dose that reaches, the arm's megamat stage error minus its base's, with the soma "
                  "strength error's change beside and part O's 0.047 and 0.24 as the table's yardsticks"),
    'specific': ("the arm's change minus the mean of the two draws' is beyond the spread on six of eight wirings "
                 "(E164's class)"),
    'soft_oracle': ("K-X at x4 or x1000 brings K0's co-response error at megamat's somata to within the family's "
                    "spread of the family's, on six of eight wirings, and validation2's likewise (spreads 0.33 and "
                    "0.34)"),
    'redundant_under_the_oracle': ("at x1000, F-N and K-N differ by less than the bars on the megamat stage error, "
                                   "every stage and every held-out panel, and by less than the spread on the "
                                   "co-response error"),
    'adds_beyond_the_oracle': "any reading on which F-N is better than K-N beyond its bar, named by the reading",
}
OUTCOMES: Dict[str, str] = {
    'rule': "on F-N, the first of (z), (a), (b), (c), (d) that applies; (e) to (k) go beside",
    'z': 'The identities or the holds fail. Nothing is read until they pass.',
    'a': 'A dose reaches the flies and is free on the gate.',
    'b': 'A dose reaches the flies only at a price.',
    'c': 'The doses move the co-response toward the flies and none reaches them.',
    'd': 'No dose moves it toward the flies.',
    'e': 'the two bases (Tom\'s question)', 'f': 'N against X', 'g': "the KC's or the panel's",
    'h': "the network against the table (part O's bound per set)", 'i': 'the form (the fill against E14\'s form)',
    'j': "at the fit's start", 'k': 'the hemibrain against the re-drawn wirings (a lead)',
}
ENTRY_CHANCES: Dict[str, str] = {
    'z': '1 in 20', 'a': '1 in 10', 'b': '3 in 10', 'c': '7 in 20', 'd': '1 in 5',
    'soft_oracle': 'about 3 in 5', 'redundant_under_the_oracle': 'about 1 in 2 on megamat, about 1 in 3 with APL16',
}
# the decisions on the planner's open points: Tom's (relayed by hal's queue session, which quotes his words) and a
# planner's ruling (a Fable subagent's, its note in the shared directory named with its sha256 as saved)
RULINGS: Dict[str, dict] = {
    'A1': dict(open_point=1, decided_by='Tom', when='2026-12-07', where="hal's terminal",
               relayed_by="hal's queue session (message to the code subagent)",
               words='go with your recommendation, add A1 as an extra arm',
               reading=("bases F and K stay; one megamat arm on A1 (E136's fit of all megamat stages at its fitted "
                        "point) as a base: its own N from its own megamat run, at x4 and x1000, on the eight wirings, "
                        "megamat input only (16 reads): A1-N")),
    'rescale': dict(open_point=2, planner_point=3, decided_by='a planner',
                    planner='a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 14:23',
                    when='2026-12-07, before the identity and before any read', note=RULINGS_NOTE,
                    note_sha256=RULINGS_NOTE_SHA256,
                    section="Before any read: the rescale (the planner's open point 3)",
                    relayed_by="hal's queue session (the code subagent's brief)",
                    supersedes=('experiments/E171_lock.json of 2026-12-07 14:21, sha256 '
                                '12479e9d2df20db6a44e28d9339a5a74a519a094c90511a3c4b8cd292ec4cbc4'),
                    reading=("the dose is a multiplication and nothing else: RESCALE 'none' for every arm, the rest's "
                             "weights the base's until the hold; F-Nsum beside (the family's N at x1000 with the "
                             "superseded lock's rescale to the base's summed weight, megamat, eight wirings, 8 reads, "
                             "no class, no letter); F-N gains x32 (x2, x4, x8, x32, x1000 on four panels, 32 reads "
                             "more); 504 reads (464 before); no class, outcome, chance, set, base or hold changes")),
}
# the places where the entry is silent and this code chose (for the lock; the planner's open points answered)
OPEN_POINTS: Tuple[str, ...] = (
    "1. The bases (the planner's point 1): the unrefitted family (F), K0 (K) and the fit's start (S) as the entry "
    "reads them, and A1 (the fit of all megamat stages at its fitted point) with one megamat arm on its own N at x4 "
    "and x1000 (16 reads), on Tom's word of 2026-12-07 (RULINGS).",
    "2. The rescale (the planner's point 3), ruled by a planner before the identity and any read (RULINGS['rescale'], "
    "notes/E171_rulings.md, which supersedes the lock of 14:21): the dose is a multiplication and nothing else. A set "
    "KC's zero-count claws are filled, the set's claws are multiplied by the dose, and the table goes to the base's "
    "breadth factor as it is (RESCALE 'none'), so the rest's weights are the base's until the hold. One arm, F-Nsum "
    "(the family's N at x1000, megamat), keeps the superseded lock's form beside: the dosed table rescaled to the "
    "base's summed weight before the breadth factor (as E164's arms), with no class and no letter. F-N gains x32 (the "
    "ladder x2, x4, x8, x32, x1000), between x8 and x1000, where N should pass the rest's response rate without the "
    "rescale. The bracket stays E139's (0.1 to 10 from the start). The probe of the hold at x1000 on the hemibrain's "
    "megamat input (probe_hold_*.json, recorded below) ended inside the bracket in both forms, the threshold at x1 in "
    "all four: without the rescale at x0.656 (F-N) and x0.895 (F-X), with it at x1.316 and x1.392. Without the "
    "rescale x1000 silences F-N's set (its APL-on response rate 0.009, the rest's 0.108; the base's set about 0.37); "
    "under it the dose saturates (0.088, the rest's 0.092). F-X's set is silenced in both forms (0 and 0.007). The "
    "tied scales of APL's input (KC->APL, bouton->APL) fall without the rescale and rise by about a third under it; "
    "APL->bouton is not tied.",
    "3. The fill (E164's m_G): the claw-number group's mean count per claw (E99's groups, GROUP_MIN 20), in the "
    "normalized weights' unit (their constant per count, checked: the normalized weights are the counts times one "
    "constant); only the set's KCs are filled; the fill comes before the dose.",
    "4. N, X and the draws are on raw counts at two or more spikes (the saved runs' responses, the unit the hold "
    "uses); N by E160's reading of record goes beside in part A only (fly values enter it). X's ties: summed APL-off "
    "spike count, then KC id (ascending). The draws: matched in (KC type, claw number) outside the base's N, a short "
    "stratum filled from the same type at the nearest claw number; seeds [171, draw, E136's seed index, the base's "
    "code].",
    "5. V: four or more of validation2's odors with APL on in the family's validation2 run; cut to N's size (broadest "
    "first by the number of odors, then summed APL-on spike count, then KC id) when it holds more than twice N's KCs.",
    "6. The identity (part I): F and K on the four panels, S and A1 on megamat, at dose 1 without the fill, on the "
    "hemibrain (the entry's one wiring per panel); every wiring's reads wait on it.",
)


def read_list() -> pd.DataFrame:
    """The readings each read is scored on (the entry's readout), one row per reading: what, where (stage, panel,
    condition), on which wirings and flies, against what, its bar or spread, and the function that reads it."""
    rows = [
        ('megamat stage error on strength by odor', 'megamat', 'all stages', 'on', 'eight wirings, all flies',
         'the base', 'bar 0.020 (E136 held-out half)', "E136 score_megamat under E139's measure"),
        ('each megamat stage and view', 'megamat', 'pn_dendrite, pn_bouton, kc_claw, kc_soma', 'on',
         'eight wirings, all flies', 'the base', 'bars 0.045, 0.015, 0.017, 0.057', 'E136 score_megamat'),
        ('megamat stage error, held-out half', 'megamat', 'all stages', 'on', 'T wirings, held-out half', 'the base',
         "E141's footing; a class that differs a near-tie", 'E136 score_megamat(half=held)'),
        ('co-response, record and matched rates', 'megamat', 'kc_soma', 'on', 'eight wirings, four flies',
         'the flies and the base', 'spread 0.64 / 0.74; inside 1.48', "E161 coresponse (E160's lock)"),
        ("co-response at validation2's baseline six", 'validation2', 'kc_soma', 'on', 'eight wirings, six flies',
         'the flies and the base', 'spread 0.33 / 0.34', "E161 coresponse, reading validation2/k"),
        ('co-response, APL16 panel', 'apl16', 'kc_soma', 'on, off', 'eight wirings, 11 / 8 recordings',
         'the flies and the base', '-', "E161 coresponse, readings apl16/on, apl16/off"),
        ('co-response on raw counts', 'all four', 'kc_soma', 'on', 'eight wirings', 'the base', 'beside',
         'E160 co_response on the run'),
        ('validation2 soma strength error', 'validation2', 'kc_soma', 'on', 'eight wirings', 'the family 1.107',
         'bar 0.038', 'E136 score_panels'),
        ('control mixtures soma strength error', 'mixtures', 'kc_soma', 'on', 'eight wirings', 'the family 0.748',
         'bar 0.027', 'E136 score_panels'),
        ('APL16 soma strength error', 'apl16', 'kc_soma', 'on, off', 'eight wirings', 'the family 1.049 / 1.161',
         'bars 0.051 / 0.090', 'E136 score_panels'),
        ('kiwi mixtures soma strength error', 'mixtures', 'kc_soma', 'on', 'eight wirings', 'the family 2.517',
         'beside', 'E136 score_e137_beside'),
        ('realism bands', 'apl16', 'kc_soma', 'on, off', 'eight wirings', 'the bands', '-',
         'E136 apl16_realism, apl16_rows'),
        ('APL-effect statistics (raw and calibrated)', 'apl16', 'kc_soma', 'on - off', 'eight wirings',
         'the flies and the base', '-', "E139 apl_effect_parts"),
        ('response rate rho; odors per KC', 'apl16', 'kc_soma', 'on, off', 'eight wirings', 'the flies', '-',
         'E136 apl16_rows'),
        ("part O's table bound for the arm's set", 'megamat', 'kc_soma', 'on', 'eight wirings', 'the arm', '-',
         'part A, part_a_table_bound.csv'),
    ]
    return pd.DataFrame(rows, columns=['reading', 'panel', 'stage', 'condition', 'wirings_and_flies', 'against',
                                       'bar_or_spread', 'read_by'])


def lock_contents(sets: Optional[Mapping] = None) -> dict:
    """The definitions the lock fixes: the bases and arms, the set rules and the sets per base and wiring (`base_sets`
    on E136's eight wirings unless `sets` is given), the form, the seeds, the start runs with their tags, sources,
    files and both response counts, the hold, the probes of the hold (`probe_hold`'s records) and part A's files with
    their sha256, the read list, the classes, outcomes, chances, RULINGS and OPEN_POINTS, with E160's, E161's and
    E164's locks' sha256. RuntimeError if the planner's ruling (RULINGS_NOTE) is not the one saved."""
    from experiments import E136_stage_population_fit as F
    from experiments import E160_coresponders as E160
    E161, E164 = _e161(), _e164()
    note = H.shared_dir() / RULINGS_NOTE
    if _sha256_file(note) != RULINGS_NOTE_SHA256:
        raise RuntimeError(f'{RULINGS_NOTE} is not the ruling of record (sha256 {RULINGS_NOTE_SHA256[:8]}...)')
    if sets is None:
        sets, recs = {}, {}
        for b in BASES:
            sets[b], recs[b] = {}, {}
            for w in F.WIRINGS:
                sets[b][w], recs[b][w] = base_sets(b, w)
    else:
        recs = None
    starts = {}
    for b, spec in BASES.items():
        for p in spec.panels:
            for w in F.WIRINGS:
                _, run = start_of(b, w, p)
                off, on = E161.family_counts(run)
                starts[f'{b}_{p}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on,
                                              files=run.files)
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)), panels=list(PANELS),
        bases={b: asdict(s) for b, s in BASES.items()}, arms={a: asdict(s) for a, s in ARMS.items()},
        n_reads=len(planned_reads()),
        set_rules=dict(spikes=SPIKES, n_min_odors=N_MIN_ODORS, x_share=X_SHARE, v_cut_ratio=V_CUT_RATIO,
                       set_seed=SET_SEED, draws=DRAWS, seeds='[SET_SEED, draw, E136 seed_index(wiring), base seed]',
                       x_order='odors with APL off, summed APL-off spike count (descending), KC id (ascending)'),
        sets=sets, set_records=recs,
        form=dict(fill="E164's m_G on a set KC's zero-count claws, before the dose",
                  dose="the set's claws multiplied by the dose, the table then as it is (RULINGS['rescale'])",
                  rescale=RESCALE,
                  rescale_differs={a: s.rescale for a, s in ARMS.items() if s.rescale != RESCALE},
                  breadth=("E161's weighted at the base's exponent, after the dose (after the rescale on an arm "
                           "whose rescale differs)"),
                  e164_group_min=E164.GROUP_MIN),
        starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)"),
        identity=dict(wirings=list(IDENTITY_WIRINGS), dose=IDENTITY_DOSE, fill=False),
        probes={f.name: dict(sha256=_sha256_file(f), **{k: v for k, v in _read_json(f).items()
                                                         if k in ('tag', 'n_set', 'forms', 'queue_commit')})
                for f in sorted(out_dir().glob('probe_hold_*.json'))},
        part_a={f.name: _sha256_file(f) for f in sorted(out_dir().glob('part_a*.*'))},
        read_list=json.loads(read_list().to_json(orient='records')),
        classes=CLASSES, outcomes=OUTCOMES, chances=ENTRY_CHANCES, open_points=list(OPEN_POINTS), rulings=RULINGS,
        locks=dict(e160=_sha256_file(E160.LOCK_COPY), e161=_sha256_file(E161.LOCK_PATH),
                   e164=_sha256_file(E164.LOCK_COPY)),
        time=_now(), host=_host())


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E171_lock.json and results/.../lock.json with the
    same bytes; commit the first before any read."""
    rec = lock_contents()
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E171_lock.json committed with no uncommitted change (unless not `check_git`)
    and the same bytes as results/.../lock.json; PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (it waits on Tom\'s word on A1; then --part lock and '
                              f'commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the score (a skeleton until the reads exist)

def part_score() -> dict:
    """The score: each variant registered with E136's score functions (as E161's `register_arms`), read on
    `read_list`'s readings against its base, CLASSES and OUTCOMES applied. Waits on the reads and on its rulings."""
    raise NotImplementedError("E171's score waits on the reads (and a rulings record, as E164's and E167's)")


# ---------------------------------------------------------------------------
# the model-output archive's params.csv

# the columns a variants.csv row takes from the read's row in `reads_table` (or, where that has none, its run.json)
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale', 'off_fixed_thr',
    'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale', 'thr_factor',
    'apl_factor', 'at_bound_thr', 'at_bound_apl', 'target_on', 'target_off', 'hold_n_sims', 'n_set', 'set_rate_on',
    'rest_rate_on', 'set_weight_share', 'set_weight_share_base', 'wAPLKC_sum_ratio', 'weights_sha256',
    'kcapl_sha256', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'input_sha256')
# the model's keyword arguments a row takes from its lane's provenance (pn_inhadd and pn_inhsc: the PN normalization
# of the base's model, E139's rung for S, A1's fitted values)
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_inh', 'kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response',
                                'one_row_per_claw', 'pn_claw_to_apl', 'pn_inhadd', 'pn_inhsc', 'prat_boutons',
                                'prat_claws', 'use_connectome_APL_weights')


def _provenance_points(root: Optional[Path] = None) -> Dict[str, dict]:
    """Per read tag, from every lane's provenance_read_<host>_<lane>.json in `root` (default out_dir()): the model's
    keyword arguments (the PN normalization's terms from the run's extra_kws where its kws have none) and the wiring's
    fit."""
    root = Path(root) if root is not None else out_dir()
    out = {}
    for p in sorted(root.glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            kws = dict(info.get('kws') or {})
            for k in ('pn_inhadd', 'pn_inhsc'):
                if kws.get(k) is None and info.get(f'extra_kws.{k}') is not None:
                    kws[k] = info[f'extra_kws.{k}']
            out[str(tag)] = dict(kws=kws, fit_folder=info.get('fit_folder'), fit_tag=info.get('fit_tag'))
    return out


def variant_kind(arm: str, dose: float, panel: str, wiring: str, start_run: Optional[str]) -> str:
    """A read in plain words, for params.csv's `kind`."""
    spec, base = ARMS[arm], BASES[ARMS[arm].base]
    form = ('without the fill (E14\'s form)' if not spec.fill else
            'zero-count claws filled first' + ('' if spec.rescale == RESCALE else
                                               f', then rescaled ({spec.rescale})'))
    return (f"{arm} x{float(dose):g}: the APL->KC weights of {base.description}'s set {spec.set} multiplied by "
            f"{float(dose):g} ({form}; {spec.description}; role {spec.role}), on the {panel} input, wiring {wiring}, "
            f"from the base's saved run {start_run} with both response rates held again at its own counts (E139's "
            "hold)")


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E164's `write_variants`): one row per
    read the archive holds (`arch`, default archive_dir(); read/<tag>_run.json), with the tag, the variant
    (`variant`), the arm, its base, set, dose, form (the fill and the rescale) and role, the panel and wiring, a
    description (`variant_kind`), the base's breadth exponent, the start run, VARIANT_READ_COLUMNS from the tag's row
    of `reads_table` (both conditions' absolute parameters, 'off_<name>' with APL off; the hold; the set's and the
    rest's response rates; the weights' hashes), the model's keyword arguments (VARIANT_KWS) and the wiring's fit from
    the lane's provenance, and where and when it ran. A run with no row in the reads or no provenance point, or a tag
    twice, is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    prov = _provenance_points()
    rows, unread, unrecorded = [], [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        if tag not in prov:
            unrecorded.append(tag)
            continue
        row = reads.loc[tag]
        arm, dose, panel, wiring = parse_tag(tag)
        spec = ARMS[arm]

        def get(c):
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                if c.startswith('off_'):
                    v = (d.get('params_off') or {}).get(c[len('off_'):])
                else:
                    v = (d.get('params') or {}).get(c, (d.get('hold') or {}).get(c))
            return v
        r = dict(tag=tag, variant=variant(arm, dose), arm=arm, base=spec.base, kc_set=spec.set, dose=dose,
                 fill=spec.fill, rescale=d.get('rescale', spec.rescale), role=spec.role, part='read', subdir='read',
                 panel=panel, wiring=wiring, reading=d.get('reading', 'read'), model=d.get('model'),
                 apl_exp=BASES[spec.base].apl_exp, start_run=d.get('start_run'), hold_form=d.get('hold_form'),
                 kind=variant_kind(arm, dose, panel, wiring, d.get('start_run')))
        r.update({c: get(c) for c in VARIANT_READ_COLUMNS})
        pv = prov[tag]
        r.update({k: pv['kws'].get(k) for k in VARIANT_KWS})
        r.update(fit_folder=pv['fit_folder'], fit_tag=pv['fit_tag'], host=row.get('host', d.get('host')),
                 lane=row.get('lane', d.get('lane')), time=row.get('time', d.get('time')),
                 lock_sha256=row.get('lock_sha256', d.get('lock_sha256')), queue_commit=row.get('queue_commit'),
                 pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    if unrecorded:
        raise ValueError(f'{len(unrecorded)} archived runs have no point in any provenance_read_*.json: '
                         f'{sorted(unrecorded)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])[:5]}')
    _write_csv(df, 'variants.csv')
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('a', 'probe', 'lock', 'identity', 'read', 'score', 'read_list', 'variants'))
    ap.add_argument('--dose', type=float, default=1000.0, help='--part probe: the dose')
    ap.add_argument('--panel', default='megamat', help='--part probe: the input')
    ap.add_argument('--wirings', default=None, help="'T', 'S', 'all' (the default) or a comma-separated list")
    ap.add_argument('--arms', nargs='*', default=None, help='default: every arm')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--index', nargs='+', help="--part read: reads of planned_reads() ('<i>' or '<i>-<j>', 0 to 503)")
    ap.add_argument('--no-bound', action='store_true', help="part A without part O's table bound")
    a = ap.parse_args(argv)
    if a.part == 'a':
        res = part_a(wirings_of(a.wirings or 'all'), bound=not a.no_bound)
        print(res['tables']['part_a_probes.csv'].to_string(index=False))
    elif a.part == 'probe':
        for arm in a.arms or ['F-N']:
            for w in wirings_of(a.wirings if a.wirings not in (None, 'all') else 'real'):
                probe_hold(arm, a.dose, w, a.panel)
    elif a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)')
    elif a.part == 'identity':
        for w in IDENTITY_WIRINGS:
            rec = identity_on(w)
            if not rec['exact']:
                raise SystemExit(f"the identity on {w} is not exact: {rec['errors']}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.arms or None, wirings_of(a.wirings) if a.wirings else None, a.reverse, a.reclaim,
                  a.index)
    elif a.part == 'read_list':
        print(read_list().to_string(index=False))
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)
    else:
        part_score()


if __name__ == '__main__':
    main()

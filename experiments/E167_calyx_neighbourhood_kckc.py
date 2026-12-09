#!/usr/bin/env python3
"""E167, the inhibition among KCs by calyx neighbourhood, and the features of the hemibrain's matrix moved into the male
CNS's two calyces (experiment_priorities.md, E167; proposed by viki 2026-12-03 12:05, approved by Tom 2026-12-07 07:11,
moved by hal 2026-12-07 09:36; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 09:25, whose
rulings on the ten open points are notes/E167_rulings.md). No fit, no search: reads at fixed scales with both response
rates held again, at doses within 5.83 times each calyx's own scale.

The question: the family's inhibition among KCs is the hemibrain's counted matrix of contacts between claws; the fitted
model needs it as that matrix (E141, E144). Does what it needs follow place among the KCs' claws (a matrix by claw
distance alone, or the counted matrix with its senders permuted within a calyx zone cell and KC type), and does a
feature of the hemibrain's matrix (its density, or its shares by pair of KC types) carry a hold into a male calyx?

Definitions (the entry's and the rulings'; fixed in experiments/E167_lock.json before any read):
- a KC's distance to another: the smallest distance between their claws' places, a claw's place E160's (the centroid
  of its PN->KC synapses, `E160_calyx_zones.kc_places`), in um (ruling 3; `kc_distances`);
- the counted matrix: the calyx's own KC x KC matrix (post x pre, mean row sum 1): the hemibrain's from olfsysm among
  the family's KCs ('first' claws, E122's), each male calyx's E130's (`counted_matrix`);
- DA, the matrix by claw distance alone (ruling 3; `distance_matrix`, DA_RULE): each receiving KC keeps its number of
  partners and its row's weights; its partners are drawn with the counted matrix's rate of contact at their distance,
  no KC type used. NN (each KC's nearest KCs as its partners) gets a step-0 table only, no read (ruling 3);
- ZP, the counted matrix with its senders permuted within zone cell x KC type (ruling 4; `zone_permutation`, ZP_RULE):
  the cell is E160's radial third crossed with its sector (12 cells); one permutation of the sending KCs within each
  (cell, type), the receivers' rows kept;
- KD, a male calyx given the hemibrain's density (ruling 5; `density_matrix`, KD_RULE): each KC takes the hemibrain's
  number of KC-KC inputs at its rank within type (E133's `rank_match`); added partners drawn by the calyx's own rate of
  contact by distance within the pair of KC types; then renormalized to the calyx's own shares by pair of KC types and
  its own summed weight;
- KS, a male calyx given the hemibrain's shares by pair of KC types: E133's arm K (`E133_builders.kckc_blocks`, the donor
  the hemibrain with 'argmax' claws, E133's; `type_share_matrix`);
- the hemibrain's reads (step 1): DA and ZP at the base point of E141 (pn_inhadd 1000 with pn_inhsc by E77's rule,
  APL->bouton x0.155) at x1, x1.8 and x5.83 of each wiring's own KC-KC scale with draw (seed) 0, and a second draw
  (seed 1) at x1.8 and x5.83, on the wirings T (P3, P4, M2, M3), each read as E141's forms are read (E136's `read_at`
  with the form as an arm of its own, `_wKCKC` in its kwargs; `read_hemibrain`); the counted matrix's reads are saved
  (E139's B at x1, E141's D1.8 and D5.8), and so is E141's shuffle within type pairs (S, x3.24), beside (ruling 9);
- the male calyces' reads (step 2): KD and KS on L and R at E144's settings D1.8 and D5.8 (x1.8 and x5.83 of the
  calyx's fitted scale, from setting B) on the real wiring and P1 to P3, each read as E144's reads are (E144's
  `hold_point` and `build` with the calyx's matrix replaced, `kckc_override`; `read_male`); the calyx's own matrix's
  reads are E144's;
- a read is one form at one dose on one wiring over the four inputs (megamat, validation2, the mixtures, APL16; ruling
  1): four points, each claimed and saved on its own; 40 reads on the hemibrain and 32 on the male calyces
  (`planned_reads`, the lock's read list, indexed 0 to 71).

Parts (CLI `--part`):
- step0 (no simulation): `--which counted` the counted matrices' tables (weight by distance and by zone, contact rates,
  density and shares by pair of KC types, the weight's relation to distance within rows), from which DA_RULE was fixed
  (ruling 3); `--which built` E144's step-0 statistics of every matrix steps 1 and 2 would build (ruling 6), with the
  same tables of distance and zone, and the builders' records; step0_table_<which>.md;
- lock: experiments/E167_lock.json and results/E167_calyx_neighbourhood_kckc/lock.json, byte-identical (the rulings'
  note verbatim with its sha256, the arms, doses, wirings, base points, classes, outcomes, the read list, the builders'
  rules, the built matrices' sha256 and the committed prediction of ruling 10); commit it before any read;
- identity (a simulation, on a lane): `--calyx H` the counted hemibrain matrix through this module's hemibrain read path
  against a saved E141 read at the same dose, wiring and panel; `--calyx L|R` the calyx's own matrix through the male
  read path against a saved E144 read; 0 differing spike counts and responses in both conditions (identity.json);
- read: `--lane <host>[-<n>]` with `--step 1 2` (the forward order; `--reverse`) or `--index <i> [<j>-<k> ...]` (reads
  of the lock's list) or `--read <arm>:<wiring>`; refused before the committed lock and the calyx's passing identity;
- score (no simulation): not written yet (`part_score`);
- variants: variants.csv for the model-output archive's params.csv.

Outputs: <shared>/results/E167_calyx_neighbourhood_kckc/ (step0_*.csv, step0.json, step0_table_<which>.md, lock.json,
identity.json, identity/, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/); the reads' runs in
outputs/E167_calyx_neighbourhood_kckc/read/ and data/model_outputs/E167_calyx_neighbourhood_kckc/read/ (E134's step-3
layout); the built matrices in outputs/E167_calyx_neighbourhood_kckc/matrices/<key>.parquet.

Holds (CLAUDE.md, the entry): Pratyush's hemibrain and male CNS only (olfsysm's tables, his KCclaw-to-KCclaw table
through E130's matrices, his PN->KC synapses through E97 and E160); no olfsysm change; nothing fitted or searched; no
dose beyond x5.83 of a calyx's own scale; nothing chosen from E138's readings of validation2. Nothing is published.

Concentrations: megamat is at 10^-3 on both sides; every APL16 number involves paa, euc and -aPine, whose model input is
the ORN data within 1 log10 unit of the flies' concentrations.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported):
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part step0 --which counted
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part step0 --which built
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part lock    # then commit E167_lock.json
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E167_calyx_neighbourhood_kckc --part identity --calyx H --lane <host>[-<n>]
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E167_calyx_neighbourhood_kckc --part read --step 1 2 --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import hashlib
import json
import math
import os
import socket
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E167_calyx_neighbourhood_kckc'
SCRIPT = 'experiments/E167_calyx_neighbourhood_kckc.py'
LOCK_COPY = H.HERE / 'experiments' / 'E167_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 09:25'
RULINGS_NOTE = 'notes/E167_rulings.md'
ENTRY = ('experiment_priorities.md item E167 (proposed by viki 2026-12-03 12:05; approved by Tom 2026-12-07 07:11, in '
         "hal's terminal; moved by hal 2026-12-07 09:36, planned by " + PLANNER + '; claimed by hal 2026-12-07 09:36)')

# E141's rounded factors (E139's K and B) and the base point's rung
RISE = 3.24
APLPN = 0.155
RUNG = 1000.0
# the doses: name -> factor on each calyx's (or wiring's) own KC-KC scale (E141's and E144's D1.8, D5.8)
DOSES: Dict[str, float] = {'D1': 1.0, 'D1.8': RISE ** 0.5, 'D5.8': RISE ** 1.5}
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
HEMI_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
MALE: Dict[str, str] = {'L': 'malecns-left', 'R': 'malecns-right'}
MALE_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'P3')
CALYCES: Tuple[str, ...] = ('H', 'L', 'R')
# each calyx's name in E160's zone tables and synapses
ZONE_CALYX: Dict[str, str] = {'H': 'hemibrain', 'L': 'malecns_left', 'R': 'malecns_right'}
# the donor of KD and KS: the hemibrain with 'argmax' claws (E133's HEMI; the same KCs, in the same order, and the same
# matrix as the family's 'first' claws, checked in `donor_matrix`)
DONOR = 'hemibrain-argmax'
# the zone cell (ruling 4): E160's radial third x its sector; the zone relations the step-0 tables read
CELL_COLUMNS: Tuple[str, str] = ('zone_radial', 'zone_sector')
ZONE_RELATIONS: Tuple[str, ...] = ('cell', 'zone_radial', 'zone_sector', 'zone_half1', 'zone_half2', 'zone_half3',
                                   'zone_module')
# the bins (um) of the DA and KD rates of contact (fixed after step 0's counted tables, ruling 3; DA_RULE), and the
# coarser bins of the step-0 tables; the last edge is beyond every distance
DA_EDGES_UM: Tuple[float, ...] = tuple([0.5 * i for i in range(20)] + [10.0 + i for i in range(10)]
                                       + [20.0, 25.0, 30.0, 1000.0])
REPORT_EDGES_UM: Tuple[float, ...] = (0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 1000.0)
NEAR_UM: Tuple[float, ...] = (1.0, 2.0, 4.0, 8.0)
# random streams: np.random.default_rng([seed, stream, ...])
RNG_DA, RNG_ZP, RNG_KD, RNG_NN = 1, 2, 3, 4
ZP_MAX_REPAIRS = 100_000
TYPES_SORTED: Tuple[str, ...] = ("a'b'", 'ab', 'g')
TYPE_COL: Dict[str, str] = {'g': 'g', "a'b'": 'apbp', 'ab': 'ab'}
# the identity's defaults per calyx: (dose, wiring, panel) of a saved read made on hal (E141's D1.8 mixtures M3, E144's
# L D5.8 apl16 P2 and R D1.8 mixtures P2)
IDENTITY_DEFAULTS: Dict[str, Tuple[str, str, str]] = {'H': ('D1.8', 'M3', 'mixtures'), 'L': ('D5.8', 'P2', 'apl16'),
                                                      'R': ('D1.8', 'P2', 'mixtures')}
# folders in place of the defaults (tests): 'results', 'local', 'archive'
DIRS: Dict[str, Path] = {}
_CACHE: dict = {}


@dataclass(frozen=True)
class Arm:
    """One form at one dose on a calyx (a variant).

    Attributes:
        name: the variant's name: '<form><seed>-<dose>' on the hemibrain (e.g. 'DA0-D5.8'), '<calyx>-<form>-<dose>' on a
            male calyx (e.g. 'L-KD-D1.8'); no '_' (it separates a tag's parts).
        calyx: 'H', 'L' or 'R'.
        form: 'DA', 'ZP' (hemibrain), 'KD' or 'KS' (male).
        seed: the builder's draw (0 or 1; KS has no draw and is 0).
        dose: a key of DOSES.
        step: '1' (hemibrain) or '2' (male).
    """
    name: str
    calyx: str
    form: str
    seed: int
    dose: str
    step: str

    @property
    def matrix_key(self) -> str:
        """The built matrix's key ('H-DA0', 'L-KD', ...): the same matrix at every dose."""
        return f'H-{self.form}{self.seed}' if self.calyx == 'H' else f'{self.calyx}-{self.form}'

    @property
    def factor(self) -> float:
        return float(DOSES[self.dose])


@dataclass(frozen=True)
class Point:
    """An arm read on one wiring and one panel's input."""
    arm: str
    panel: str
    wiring: str


FORM_LABELS: Dict[str, str] = {
    'DA': "the matrix by claw distance alone (each KC's number of partners and row weights kept, partners drawn by the "
          "counted matrix's rate of contact at their distance)",
    'ZP': 'the counted matrix with its senders permuted within zone cell (radial third x sector) and KC type',
    'KD': "the calyx's matrix given the hemibrain's density (inputs per KC at its rank within type)",
    'KS': "the calyx's matrix given the hemibrain's shares by pair of KC types (E133's arm K)",
}


def hemibrain_arms() -> List[Arm]:
    """Step 1's ten arms (ruling 1), in a forward lane's order: seed 0 at D5.8, D1.8 and D1, then seed 1 at D5.8 and
    D1.8 (ruling 7: x5.83 decides (a) and (b)), DA before ZP at each."""
    out = []
    for seed, doses in ((0, ('D5.8', 'D1.8', 'D1')), (1, ('D5.8', 'D1.8'))):
        for d in doses:
            for f in ('DA', 'ZP'):
                out.append(Arm(f'{f}{seed}-{d}', 'H', f, seed, d, '1'))
    return out


def male_arms() -> List[Arm]:
    """Step 2's eight arms (ruling 1): KD and KS on L and R at D5.8 and D1.8 (ruling 2), in a forward lane's order."""
    return [Arm(f'{c}-{f}-{d}', c, f, 0, d, '2') for c in MALE for d in ('D5.8', 'D1.8') for f in ('KD', 'KS')]


ARMS: Dict[str, Arm] = {a.name: a for a in hemibrain_arms() + male_arms()}


def wirings_of(arm: str) -> Tuple[str, ...]:
    return HEMI_WIRINGS if ARMS[arm].calyx == 'H' else MALE_WIRINGS


def planned_reads(steps: Sequence[str] = ('1', '2')) -> List[Tuple[str, str]]:
    """The reads (arm, wiring) of the numbered steps in a forward lane's order (the arms' order, then the wirings): 40
    on the hemibrain (step 1), 32 on the male calyces (step 2). The lock's read list is `planned_reads(('1', '2'))`, its
    index a read's index."""
    out = []
    for s in steps:
        if s not in ('1', '2'):
            raise ValueError(f'step {s!r}')
        out += [(a.name, w) for a in ARMS.values() if a.step == s for w in wirings_of(a.name)]
    return out


def read_points(arm: str, wiring: str) -> List[Point]:
    """A read's four points, in PANELS' order."""
    check_read(arm, wiring)
    return [Point(arm, p, wiring) for p in PANELS]


def check_read(arm: str, wiring: str) -> None:
    if arm not in ARMS or wiring not in wirings_of(arm):
        raise ValueError(f'({arm!r}, {wiring!r}) is not a read of {EXPERIMENT}')


def point_tag(pt: Point) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'DA0-D5.8_megamat_P3', 'L-KD-D1.8_apl16_P2'."""
    check_read(pt.arm, pt.wiring)
    if pt.panel not in PANELS:
        raise ValueError(f'{pt}')
    return f'{pt.arm}_{pt.panel}_{pt.wiring}'


def parse_tag(tag: str) -> Point:
    a, p, w = str(tag).split('_')
    pt = Point(a, p, w)
    point_tag(pt)
    return pt


# ---------------------------------------------------------------------------
# folders, small helpers

def results_dir() -> Path:
    """<shared>/results/E167_calyx_neighbourhood_kckc/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E167_calyx_neighbourhood_kckc/[<part>/] (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E167_calyx_neighbourhood_kckc/ (not created)."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def read_dirs() -> List[Path]:
    """Where the reads' runs are saved and looked for: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    return str(x)


def _write_json(path: Path, obj) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=_json_default) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def file_record(path: Path) -> dict:
    """{'path' ('<shared>/...' or '<repo>/...' where it is under either), 'bytes', 'sha256'} of a file."""
    p = Path(path).resolve()
    rel = str(p)
    for root, tag in ((H.shared_dir().resolve(), '<shared>'), (H.HERE.resolve(), '<repo>')):
        try:
            rel = f'{tag}/{p.relative_to(root)}'
            break
        except ValueError:
            continue
    return dict(path=rel, bytes=p.stat().st_size, sha256=sha256_file(p))


def matrix_sha256(M: pd.DataFrame) -> str:
    """E77's `frame_sha256` (the values as little-endian float64, the index and the columns)."""
    from experiments.E77_input_screen import frame_sha256
    return frame_sha256(M)


def _fsum(x) -> float:
    return math.fsum(np.asarray(x, dtype=float).ravel().tolist())


def commits() -> Dict[str, object]:
    """The checkouts' commits and dirty flags (`H.code_commits()`, scalars only)."""
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


# ---------------------------------------------------------------------------
# the inputs of the builders (no simulation)

def calyx_places(calyx: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """A calyx's KCs' places and claws' places (E160's `kc_places` on its PN->KC synapses, `E160.synapses`; 8 nm
    voxels): (kcs: index kc_id, x, y, z, ...; claws: kc_id, claw_id, x, y, z, n_synapses). Cached in the process."""
    key = ('places', calyx)
    if key not in _CACHE:
        from experiments import E160_calyx_zones as Z
        _CACHE[key] = Z.kc_places(Z.synapses(ZONE_CALYX[calyx]))
    return _CACHE[key]


def kc_distances(kc_ids: Sequence[int], claws: pd.DataFrame, kcs: Optional[pd.DataFrame] = None
                 ) -> Tuple[np.ndarray, List[int]]:
    """The KCs' distances (n x n, um, `kc_ids` order on both axes): the smallest distance between their claws' places
    (ruling 3), 0 on the diagonal. A KC without a placed claw takes its KC place (`kcs`' x, y, z: E160's centroid of its
    PN->KC synapses) as its one claw place; KeyError if it has neither.

    Args:
        kc_ids: the model's KC IDs.
        claws: the claws' places (kc_id, claw_id, x, y, z; 8 nm voxels).
        kcs: the KCs' places (index kc_id; x, y, z), for KCs without a placed claw.

    Returns:
        (D, the KCs that took their KC place).
    """
    from experiments.E160_calyx_zones import VOXEL_UM
    ids = [int(k) for k in kc_ids]
    pos = {k: i for i, k in enumerate(ids)}
    if len(pos) != len(ids):
        raise ValueError('duplicated KC IDs')
    cl = claws[claws['kc_id'].isin(ids)][['kc_id', 'claw_id', 'x', 'y', 'z']]
    have = set(int(k) for k in cl['kc_id'])
    miss = [k for k in ids if k not in have]
    if miss:
        if kcs is None:
            raise KeyError(f'{len(miss)} KCs without a placed claw and no KC places given: {miss[:5]}')
        add = kcs.loc[miss, ['x', 'y', 'z']].reset_index()
        add.columns = ['kc_id', 'x', 'y', 'z']
        add['claw_id'] = -1
        cl = pd.concat([cl, add[['kc_id', 'claw_id', 'x', 'y', 'z']]], ignore_index=True)
    cl = cl.assign(code=cl['kc_id'].map(pos).astype(np.int64)).sort_values(['code', 'claw_id'], kind='stable')
    P = cl[['x', 'y', 'z']].to_numpy(dtype=float) * VOXEL_UM
    code = cl['code'].to_numpy()
    starts = np.flatnonzero(np.r_[True, code[1:] != code[:-1]])
    ends = np.r_[starts[1:], len(code)]
    n = len(ids)
    if len(starts) != n:
        raise RuntimeError('a KC has no place')
    D = np.empty((n, n))
    for a in range(n):
        d = np.sqrt(((P[starts[a]:ends[a], None, :] - P[None, :, :]) ** 2).sum(axis=-1)).min(axis=0)
        D[a] = np.minimum.reduceat(d, starts)
    D = np.minimum(D, D.T)
    np.fill_diagonal(D, 0.0)
    return D, miss


def model_kcs(calyx: str) -> Tuple[pd.Index, pd.DataFrame]:
    """A calyx's model KC IDs (in the model's order) and its claw x bouton wiring without a simulation (E130's
    `step0_wiring_only`): the hemibrain's 'first' claws (the family's; the same KCs as E122's `model_kc_index`, checked)
    or the male calyx's."""
    key = ('kcs', calyx)
    if key not in _CACHE:
        from experiments import E130_malecns_family as E130
        W = E130.step0_wiring_only(E130.FIRST if calyx == 'H' else MALE[calyx])
        ids = E130.model_kc_ids(W)
        if calyx == 'H':
            from experiments import E122_feedback_neuron as E122
            fam = pd.Index(E122.model_kc_index('real').get_level_values(H.KC_ID_LEVEL))
            if not fam.equals(pd.Index(ids)):
                raise RuntimeError("the 'first' wiring's KCs are not the family's")
        _CACHE[key] = (ids, W)
    return _CACHE[key]


def counted_matrix(calyx: str) -> Tuple[pd.DataFrame, pd.Series]:
    """A calyx's counted KC x KC matrix among the model's KCs (post x pre, mean row sum 1) and the KCs' types (indexed
    as the matrix): the hemibrain's from olfsysm (`connectome_KCKC_weights`, as fit_mb_model builds it; E122's
    `hemibrain_kckc`) among the family's KCs, a male calyx's E130's (`malecns_kckc`, the matrix E144's reads pass)."""
    key = ('counted', calyx)
    if key not in _CACHE:
        from experiments import E130_malecns_family as E130
        ids, W = model_kcs(calyx)
        if calyx == 'H':
            from experiments import E122_feedback_neuron as E122
            M = E122.hemibrain_kckc(ids)
        else:
            M = E130.malecns_kckc(MALE[calyx], ids)
        types = E130.kc_types_of_wiring(W).reindex(pd.Index(M.index, name=H.KC_ID_LEVEL))
        if types.isna().any():
            raise RuntimeError(f'{calyx}: KCs without a type')
        types.index = M.index
        _CACHE[key] = (M, types)
    return _CACHE[key]


def donor_matrix() -> Tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """The donor of KD and KS: the hemibrain with 'argmax' claws (E133's HEMI): its matrix (E133's `hemibrain_kckc`, from
    olfsysm), its KCs' types and its wiring; RuntimeError unless its KCs and matrix are the family's ('first')."""
    if 'donor' not in _CACHE:
        from experiments import E130_malecns_family as E130
        from experiments import E133_builders as B
        W = E130.step0_wiring_only(DONOR)
        M = B.hemibrain_kckc(W)
        Mf, _ = counted_matrix('H')
        if not B._same(M, Mf):
            raise RuntimeError("the 'argmax' hemibrain's matrix is not the family's")
        types = B._kc_types(W).reindex(M.index)
        types.index = M.index
        _CACHE['donor'] = (M, types, W)
    return _CACHE['donor']


def calyx_distances(calyx: str) -> Tuple[np.ndarray, List[int]]:
    """`kc_distances` of a calyx's model KCs (the counted matrix's order), cached."""
    key = ('D', calyx)
    if key not in _CACHE:
        M, _ = counted_matrix(calyx)
        kcs, claws = calyx_places(calyx)
        _CACHE[key] = kc_distances(list(M.index), claws, kcs)
    return _CACHE[key]


def zone_table(calyx: str) -> pd.DataFrame:
    """E160's zones_<calyx>.parquet (results/E160_coresponders/), indexed by kc_id."""
    key = ('zones', calyx)
    if key not in _CACHE:
        z = pd.read_parquet(zone_file(calyx))
        _CACHE[key] = z.set_index('kc_id')
    return _CACHE[key]


def zone_file(calyx: str) -> Path:
    return H.results_dir('E160_coresponders') / f'zones_{ZONE_CALYX[calyx]}.parquet'


def zone_cells(calyx: str, kc_ids: Sequence[int]) -> pd.Series:
    """Each KC's zone cell (ruling 4): '<radial third>/<sector>' from E160's zones_<calyx>.parquet; KeyError for a KC
    without a zone."""
    z = zone_table(calyx).reindex(pd.Index(kc_ids))
    if z[list(CELL_COLUMNS)].isna().any().any():
        raise KeyError(f'{calyx}: KCs without a zone cell')
    return pd.Series((z[CELL_COLUMNS[0]].astype(str) + '/' + z[CELL_COLUMNS[1]].astype(str)).to_numpy(),
                     index=pd.Index(kc_ids))


def zone_labels(calyx: str, kc_ids: Sequence[int]) -> Dict[str, np.ndarray]:
    """The KCs' zone labels per relation of ZONE_RELATIONS that the calyx has ('cell' from `zone_cells`)."""
    z = zone_table(calyx).reindex(pd.Index(kc_ids))
    out = {'cell': zone_cells(calyx, kc_ids).to_numpy(dtype=object)}
    for r in ZONE_RELATIONS[1:]:
        if r in z.columns:
            out[r] = z[r].astype(object).to_numpy()
    return out


# ---------------------------------------------------------------------------
# rates of contact

def bin_index(D: np.ndarray, edges: Sequence[float] = DA_EDGES_UM) -> np.ndarray:
    """Each distance's bin of `edges` ([lo, hi)); ValueError for a distance beyond the last edge."""
    e = np.asarray(edges, dtype=float)
    b = np.searchsorted(e, D, side='right') - 1
    if (b < 0).any() or (b >= len(e) - 1).any():
        raise ValueError('a distance outside the bins')
    return b


def contact_rates(A: np.ndarray, D: np.ndarray, edges: Sequence[float] = DA_EDGES_UM,
                  rows: Optional[np.ndarray] = None, cols: Optional[np.ndarray] = None) -> pd.DataFrame:
    """The rate of contact by distance bin: per bin the ordered pairs (receiver, sender; the diagonal excluded; within
    `rows` x `cols` if given, boolean masks of the receivers and senders), those with a nonzero entry, their share
    (the rate), and the weight on them."""
    n = A.shape[0]
    off = ~np.eye(n, dtype=bool)
    if rows is not None or cols is not None:
        rm = np.ones(n, dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
        cm = np.ones(n, dtype=bool) if cols is None else np.asarray(cols, dtype=bool)
        off = off & rm[:, None] & cm[None, :]
    b = bin_index(D, edges)
    nb = len(edges) - 1
    pairs = np.bincount(b[off], minlength=nb)
    nz = off & (A > 0)
    cont = np.bincount(b[nz], minlength=nb)
    w = np.bincount(b[nz], weights=A[nz], minlength=nb)
    with np.errstate(invalid='ignore', divide='ignore'):
        rate = np.where(pairs > 0, cont / np.maximum(pairs, 1), 0.0)
    return pd.DataFrame(dict(bin_lo=np.asarray(edges[:-1], dtype=float), bin_hi=np.asarray(edges[1:], dtype=float),
                             n_pairs=pairs, n_contacts=cont, rate=rate, weight=w))


# ---------------------------------------------------------------------------
# the builders

def _rows_of(A: np.ndarray) -> List[np.ndarray]:
    n = A.shape[0]
    return [np.flatnonzero((A[i] > 0) & (np.arange(n) != i)) for i in range(n)]


def distance_matrix(M: pd.DataFrame, D: np.ndarray, seed: int, edges: Sequence[float] = DA_EDGES_UM
                    ) -> Tuple[pd.DataFrame, dict]:
    """DA (ruling 3, DA_RULE): each receiving KC draws as many senders as it has partners in `M`, without replacement
    among all other KCs, with probability proportional to `M`'s rate of contact in its distance bin (`contact_rates`
    over all pairs, no KC type used); its own nonzero weights are given to the drawn senders in a random order. So
    every row keeps its weights (its sum, its number of partners), and the matrix its density.

    Returns:
        (the matrix, `M`'s index and columns; its record: the rates' bins, KCs with partners, the share of partners kept
        from `M`).
    """
    A = M.to_numpy(dtype=float)
    n = A.shape[0]
    rates = contact_rates(A, D, edges)
    R = rates['rate'].to_numpy()[bin_index(D, edges)]
    np.fill_diagonal(R, 0.0)
    rng = np.random.default_rng([int(seed), RNG_DA])
    out = np.zeros_like(A)
    kept = total = 0
    for i, j in enumerate(_rows_of(A)):
        k = len(j)
        if k == 0:
            continue
        p = R[i]
        if int((p > 0).sum()) < k:
            raise RuntimeError(f'DA: KC {M.index[i]} has {k} partners and {int((p > 0).sum())} candidates')
        new = rng.choice(n, size=k, replace=False, p=p / p.sum())
        out[i, new] = A[i, j][rng.permutation(k)]
        kept += len(np.intersect1d(new, j))
        total += k
    rec = dict(form='DA', seed=int(seed), n_kcs=n, n_bins=len(edges) - 1, partners=int(total),
               partners_kept_share=kept / total if total else np.nan)
    return pd.DataFrame(out, index=M.index, columns=M.columns), rec


def nearest_matrix(M: pd.DataFrame, D: np.ndarray, seed: int = 0) -> Tuple[pd.DataFrame, dict]:
    """NN (ruling 3: a step-0 table only, no read): each receiving KC's partners are its k nearest other KCs (k its
    number of partners in `M`; ties by the KCs' order), its own weights given to them in a random order."""
    A = M.to_numpy(dtype=float)
    n = A.shape[0]
    rng = np.random.default_rng([int(seed), RNG_NN])
    out = np.zeros_like(A)
    for i, j in enumerate(_rows_of(A)):
        k = len(j)
        if k == 0:
            continue
        d = D[i].copy()
        d[i] = np.inf
        new = np.argsort(d, kind='stable')[:k]
        out[i, new] = A[i, j][rng.permutation(k)]
    return pd.DataFrame(out, index=M.index, columns=M.columns), dict(form='NN', seed=int(seed), n_kcs=n)


def zone_permutation(M: pd.DataFrame, cells: pd.Series, types: pd.Series, seed: int) -> Tuple[pd.DataFrame, dict]:
    """ZP (ruling 4, ZP_RULE): one permutation of the sending KCs (the columns) within each (zone cell, KC type) group,
    numpy's default_rng([seed, RNG_ZP]) over the groups in sorted order; the receivers' rows are kept, each row's weights
    moving with their senders. A receiver that would receive from itself has the sender landing on it swapped with
    another sender of the same group, drawn at random among those whose swap leaves no self-contact, until none is left
    (RuntimeError after ZP_MAX_REPAIRS). With every group a single KC, `M` itself.

    Returns:
        (the matrix; its record: groups, KCs moved, self-contacts repaired).
    """
    A = M.to_numpy(dtype=float)
    n = A.shape[0]
    c = cells.reindex(M.columns).to_numpy(dtype=object)
    t = types.reindex(M.columns).to_numpy(dtype=object)
    if pd.isna(c).any() or pd.isna(t).any():
        raise ValueError('ZP: KCs without a cell or type')
    key = np.asarray([f'{a}|{b}' for a, b in zip(c, t)], dtype=object)
    rng = np.random.default_rng([int(seed), RNG_ZP])
    perm = np.arange(n)
    groups = sorted(set(key))
    for g in groups:
        idx = np.flatnonzero(key == g)
        perm[idx] = idx[rng.permutation(len(idx))]
    rec = dict(form='ZP', seed=int(seed), n_kcs=n, n_groups=len(groups),
               n_singleton_groups=int(sum((key == g).sum() == 1 for g in groups)))
    if (perm == np.arange(n)).all():
        rec.update(kcs_moved=0, self_contacts_repaired=0)
        return M, rec
    # column j of A lands at column perm[j]; receiver i would receive from itself where A[i, inv[i]] > 0
    inv = np.empty(n, dtype=np.int64)
    inv[perm] = np.arange(n)
    repaired = 0
    for _ in range(ZP_MAX_REPAIRS):
        bad = np.flatnonzero(A[np.arange(n), inv] > 0)
        if not len(bad):
            break
        i = int(bad[0])
        j = int(inv[i])
        cand = np.flatnonzero(key == key[j])
        cand = cand[cand != j]
        # swapping the targets of j and k: column k lands on i, column j on perm[k]
        ok = cand[(A[i, cand] == 0) & (A[perm[cand], j] == 0) & (perm[cand] != i)]
        if not len(ok):
            raise RuntimeError(f'ZP: no swap removes the self-contact of KC {M.index[i]}')
        k = int(rng.choice(ok))
        perm[j], perm[k] = perm[k], perm[j]
        inv[perm[j]], inv[perm[k]] = j, k
        repaired += 1
    else:
        raise RuntimeError('ZP: self-contacts left after the repairs')
    out = np.zeros_like(A)
    out[:, perm] = A
    rec.update(kcs_moved=int((perm != np.arange(n)).sum()), self_contacts_repaired=repaired)
    return pd.DataFrame(out, index=M.index, columns=M.columns), rec


def block_rates(A: np.ndarray, D: np.ndarray, types: np.ndarray, edges: Sequence[float] = DA_EDGES_UM
                ) -> Dict[Tuple[str, str], np.ndarray]:
    """Per (receiving type, sending type), the rate of contact per bin of `edges` (`contact_rates` within the block)."""
    out = {}
    for a in sorted(set(types)):
        for b in sorted(set(types)):
            out[(a, b)] = contact_rates(A, D, edges, rows=types == a, cols=types == b)['rate'].to_numpy()
    return out


def density_matrix(M: pd.DataFrame, types: pd.Series, D: np.ndarray, donor: pd.DataFrame, donor_types: pd.Series,
                   seed: int = 0, edges: Sequence[float] = DA_EDGES_UM) -> Tuple[pd.DataFrame, dict]:
    """KD (ruling 5, KD_RULE): the host `M` given the donor's density.

    - Each KC's number of KC-KC inputs (its row's nonzero entries) becomes the donor's at its rank within type: E133's
      `rank_match` within each type (sorted types, default_rng([seed, RNG_KD, type index]) for the ties); a type the
      donor lacks keeps its counts.
    - A KC that gains draws its added senders among the KCs that are not yet its partners (itself excluded), without
      replacement, with probability proportional to the host's own rate of contact in their distance bin within the
      pair (its type, the sender's type) (`block_rates`); each added entry takes a weight drawn at random from the
      host's own nonzero weights of that pair of types (default_rng([seed, RNG_KD, 100])).
    - A KC that loses drops that many of its partners, drawn uniformly at random (the same generator).
    - Each block (receiving type, sending type) is then scaled to the host's own summed weight of the block, and the
      matrix by one factor to the host's summed weight, so the shares by pair of KC types and the summed weight are the
      host's and a dose stays the same multiple of the calyx's scale.
    With the donor's counts the host's at every rank (e.g. the donor the host), `M` itself.

    Returns:
        (the matrix; its record: partners added and dropped, KCs gaining and losing, the inputs per KC before, after and
        in the donor, the block factors' range, the global factor).
    """
    from experiments.E133_builders import rank_match
    A = M.to_numpy(dtype=float)
    n = A.shape[0]
    t = types.reindex(M.index).to_numpy(dtype=object)
    Ad = donor.to_numpy(dtype=float)
    td = donor_types.reindex(donor.index).to_numpy(dtype=object)
    if pd.isna(t).any() or pd.isna(td).any():
        raise ValueError('KD: KCs without a type')
    rows = _rows_of(A)
    cnt = np.asarray([len(j) for j in rows], dtype=np.int64)
    cnt_d = np.asarray([len(j) for j in _rows_of(Ad)], dtype=np.int64)
    target = cnt.copy()
    for ti, ty in enumerate(sorted(set(t))):
        m, md = t == ty, td == ty
        if md.any():
            target[m] = rank_match(cnt[m], cnt_d[md], np.random.default_rng([int(seed), RNG_KD, ti]))
    rec = dict(form='KD', seed=int(seed), n_kcs=n, inputs_per_kc_host=float(cnt.mean()),
               inputs_per_kc_donor=float(cnt_d.mean()), inputs_per_kc_after=float(target.mean()),
               kcs_gaining=int((target > cnt).sum()), kcs_losing=int((target < cnt).sum()),
               partners_added=int(np.maximum(target - cnt, 0).sum()), partners_dropped=int(np.maximum(cnt - target, 0).sum()))
    if (target == cnt).all():
        rec.update(block_factor_min=1.0, block_factor_max=1.0, global_factor=1.0)
        return M, rec
    rates = block_rates(A, D, t, edges)
    b = bin_index(D, edges)
    weights = {(a, c): A[np.ix_(t == a, t == c)][A[np.ix_(t == a, t == c)] > 0] for a in sorted(set(t))
               for c in sorted(set(t))}
    rng = np.random.default_rng([int(seed), RNG_KD, 100])
    out = A.copy()
    for i in range(n):
        dlt = int(target[i] - cnt[i])
        if dlt == 0:
            continue
        if dlt < 0:
            drop = rng.choice(rows[i], size=-dlt, replace=False)
            out[i, drop] = 0.0
            continue
        p = np.zeros(n)
        for c in sorted(set(t)):
            mc = t == c
            p[mc] = rates[(t[i], c)][b[i, mc]]
        p[rows[i]] = 0.0
        p[i] = 0.0
        if int((p > 0).sum()) < dlt:
            raise RuntimeError(f'KD: KC {M.index[i]} needs {dlt} senders and has {int((p > 0).sum())} candidates')
        new = rng.choice(n, size=dlt, replace=False, p=p / p.sum())
        for j in new:
            w = weights[(t[i], t[j])]
            out[i, j] = float(w[rng.integers(len(w))])
    ts = sorted(set(t))
    F = np.ones((n, n))
    facs = []
    for a in ts:
        for c in ts:
            ia, ic = np.flatnonzero(t == a), np.flatnonzero(t == c)
            sh, sn = _fsum(A[np.ix_(ia, ic)]), _fsum(out[np.ix_(ia, ic)])
            if sn > 0:
                F[np.ix_(ia, ic)] = sh / sn
                facs.append(sh / sn)
    scaled = out * F
    g = _fsum(A) / _fsum(scaled)
    rec.update(block_factor_min=float(min(facs)), block_factor_max=float(max(facs)), global_factor=float(g))
    return pd.DataFrame(scaled * g, index=M.index, columns=M.columns), rec


def type_share_matrix(M: pd.DataFrame, W: pd.DataFrame, donor: pd.DataFrame, donor_W: pd.DataFrame,
                      calyx: str = 'host', donor_calyx: str = 'donor') -> Tuple[pd.DataFrame, dict]:
    """KS: E133's arm K (`E133_builders.kckc_blocks`) on tables holding only the wiring (for the KCs' types) and the
    matrix: each block (receiving type, sending type) of `M` scaled to the donor's share of the summed weight, then the
    matrix to `M`'s summed weight. With the donor the host, `M` itself (E133's identity).

    Returns:
        (the matrix; E133's record of the transplant: the block factors, the rescale, the within-type shares).
    """
    from experiments import E133_builders as B
    host = dict(calyx=calyx, seed=0, W=W, kckc=M, wnorm={}, meta={})
    don = dict(calyx=donor_calyx, seed=0, W=donor_W, kckc=donor, wnorm={}, meta={})
    T = B.kckc_blocks(host, don, seed=0)
    rec = dict((T['meta'].get('transplant') or {}).get('parts', {}).get('K') or {})
    return T['kckc'], dict(form='KS', seed=0, n_kcs=len(M), **rec)


def build_matrix(key: str) -> Tuple[pd.DataFrame, dict]:
    """A built matrix by its key ('H-DA0', 'H-DA1', 'H-ZP0', 'H-ZP1', 'H-NN0', 'L-KD', 'L-KS', 'R-KD', 'R-KS') from the
    calyx's inputs, cached in the process: (matrix, record with its sha256)."""
    ck = ('built', key)
    if ck in _CACHE:
        return _CACHE[ck]
    calyx, form = key.split('-')
    M, types = counted_matrix(calyx)
    if calyx == 'H':
        seed = int(form[2:])
        form = form[:2]
        D, _ = calyx_distances('H')
        if form == 'DA':
            X, rec = distance_matrix(M, D, seed)
        elif form == 'ZP':
            X, rec = zone_permutation(M, zone_cells('H', list(M.index)), types, seed)
        elif form == 'NN':
            X, rec = nearest_matrix(M, D, seed)
        else:
            raise ValueError(key)
    else:
        Md, td, Wd = donor_matrix()
        if set(types) != set(td):
            raise RuntimeError(f"{key}: the calyx's KC types {sorted(set(types))} are not the donor's {sorted(set(td))}")
        if form == 'KD':
            D, _ = calyx_distances(calyx)
            X, rec = density_matrix(M, types, D, Md, td, 0)
        elif form == 'KS':
            _, W = model_kcs(calyx)
            X, rec = type_share_matrix(M, W, Md, Wd, MALE[calyx], DONOR)
        else:
            raise ValueError(key)
    if not (X.index.equals(M.index) and X.columns.equals(M.columns)):
        raise RuntimeError(f'{key}: the built matrix is not indexed as the counted one')
    rec = dict(rec, key=key, calyx=calyx, sha256=matrix_sha256(X), counted_sha256=matrix_sha256(M))
    _CACHE[ck] = (X, rec)
    return X, rec


BUILT_KEYS: Tuple[str, ...] = ('H-DA0', 'H-DA1', 'H-ZP0', 'H-ZP1', 'L-KD', 'L-KS', 'R-KD', 'R-KS')
TABLE_ONLY_KEYS: Tuple[str, ...] = ('H-NN0',)


def arm_matrix(arm: str, lock: Optional[Mapping] = None) -> pd.DataFrame:
    """The built matrix of an arm (`build_matrix` of its key), checked against the lock's sha256 when `lock` is given
    (RuntimeError otherwise)."""
    a = ARMS[arm]
    X, rec = build_matrix(a.matrix_key)
    if lock is not None:
        want = lock['matrices'][a.matrix_key]['sha256']
        if rec['sha256'] != want:
            raise RuntimeError(f"{arm}: the built matrix's sha256 {rec['sha256'][:12]} is not the lock's {want[:12]}")
    return X


def write_matrices(keys: Sequence[str] = BUILT_KEYS) -> Dict[str, str]:
    """The built matrices to outputs/.../matrices/<key>.parquet (columns as strings, as parquet needs), for the
    archive; returns their paths."""
    out = {}
    for k in keys:
        X, _ = build_matrix(k)
        p = local_dir('matrices') / f'{k}.parquet'
        Y = X.copy()
        Y.columns = Y.columns.astype(str)
        Y.to_parquet(p)
        out[k] = str(p)
    return out


# ---------------------------------------------------------------------------
# step 0's tables

def distance_table(A: np.ndarray, D: np.ndarray, edges: Sequence[float] = REPORT_EDGES_UM) -> pd.DataFrame:
    """Per bin of `edges`: the pairs, contacts, rate of contact, and the shares of the pairs and of the weight."""
    t = contact_rates(A, D, edges)
    off = ~np.eye(A.shape[0], dtype=bool)
    t['pair_share'] = t['n_pairs'] / off.sum()
    t['weight_share'] = t['weight'] / _fsum(A[off])
    return t


def near_summary(A: np.ndarray, D: np.ndarray) -> dict:
    """How much of the weight joins near KCs: the shares of the weight and of the pairs within each of NEAR_UM, their
    ratio, the weight-weighted mean distance against the pairs' mean, and the median distance of the contacts."""
    off = ~np.eye(A.shape[0], dtype=bool)
    w = A[off]
    d = D[off]
    tot = _fsum(w)
    rec = dict(mean_distance_weighted=float((w * d).sum() / tot), mean_distance_pairs=float(d.mean()),
               median_distance_contacts=float(np.median(d[w > 0])) if (w > 0).any() else np.nan)
    rec['mean_distance_ratio'] = rec['mean_distance_weighted'] / rec['mean_distance_pairs']
    for u in NEAR_UM:
        m = d <= u
        ws, ps = float(w[m].sum() / tot), float(m.mean())
        rec.update({f'weight_within_{u:g}um': ws, f'pairs_within_{u:g}um': ps,
                    f'ratio_within_{u:g}um': ws / ps if ps > 0 else np.nan})
    return rec


def zone_summary(A: np.ndarray, labels: Mapping[str, np.ndarray]) -> List[dict]:
    """Per zone relation (the same cell, radial third, sector, half, module): the shares of the pairs and of the weight
    between KCs in the same zone, and their ratio (1: no preference)."""
    off = ~np.eye(A.shape[0], dtype=bool)
    tot = _fsum(A[off])
    out = []
    for r, lab in labels.items():
        lab = np.asarray(lab, dtype=object)
        ok = ~pd.isna(lab)
        same = (lab[:, None] == lab[None, :]) & ok[:, None] & ok[None, :] & off
        ps = float(same.sum() / off.sum())
        ws = float(A[same].sum() / tot)
        out.append(dict(relation=r, pair_share=ps, weight_share=ws, ratio=ws / ps if ps > 0 else np.nan,
                        n_zones=int(len(set(lab[ok])))))
    return out


def weight_distance(A: np.ndarray, D: np.ndarray) -> dict:
    """Whether the weight of a contact follows the distance (DA_RULE's weights): the Spearman correlation of the nonzero
    weights with the distance, over all contacts and within rows (the mean and median over rows with three or more
    contacts and unequal weights), and the share of contacts at the modal weight."""
    from scipy.stats import spearmanr
    off = ~np.eye(A.shape[0], dtype=bool)
    nz = (A > 0) & off
    rr = []
    for i in range(A.shape[0]):
        j = np.flatnonzero(nz[i])
        if len(j) >= 3 and np.ptp(A[i, j]) > 0 and np.ptp(D[i, j]) > 0:
            rr.append(spearmanr(A[i, j], D[i, j]).correlation)
    v = A[nz]
    _, cnt = np.unique(v, return_counts=True)
    return dict(spearman_all=float(spearmanr(v, D[nz]).correlation), spearman_rows_mean=float(np.nanmean(rr)),
                spearman_rows_median=float(np.nanmedian(rr)), n_rows=len(rr), modal_weight_share=float(cnt.max() / len(v)),
                n_weight_values=int(len(cnt)))


def density_row(A: np.ndarray) -> dict:
    n = A.shape[0]
    off = ~np.eye(n, dtype=bool)
    nz = int(((A > 0) & off).sum())
    return dict(n_kcs=n, nonzero=nz, density=nz / float(n * (n - 1)), inputs_per_kc_mean=nz / float(n),
                total_weight=_fsum(A), diagonal_weight=float(np.trace(A)))


def matrices_for_step0(which: str) -> Dict[str, Tuple[str, pd.DataFrame]]:
    """name -> (calyx, matrix) of step 0's matrices: 'counted' the three counted matrices; 'built' those with every
    matrix steps 1 and 2 would build (BUILT_KEYS), NN (a table only) and E141's saved shuffle within type pairs ('H-SH',
    E122's SH, beside, ruling 9)."""
    out = {c: (c, counted_matrix(c)[0]) for c in CALYCES}
    if which == 'built':
        from experiments import E122_feedback_neuron as E122
        M, types = counted_matrix('H')
        out['H-SH'] = ('H', E122.arm_matrix('SH', M, types.to_numpy(dtype=object)))
        for k in BUILT_KEYS + TABLE_ONLY_KEYS:
            out[k] = (k.split('-')[0], build_matrix(k)[0])
    return out


def step0_tables(which: str = 'counted') -> Dict[str, pd.DataFrame]:
    """Step 0's tables of the matrices of `matrices_for_step0(which)`, each on its calyx's distances and zones:
    'distance' (`distance_table` per matrix), 'near' (`near_summary`), 'zones' (`zone_summary`), 'matrices' (density
    and E144's `matrix_table`: inputs per KC, unevenness, reciprocity, co-input preference on the calyx's real wiring,
    the within-type share and the shares by pair of KC types), 'weight_distance' (counted only) and 'rates' (the
    counted matrices' rates of contact in DA_EDGES_UM bins, over all pairs and per pair of KC types)."""
    from experiments import E144_a1_malecns_calyces as E144
    mats = matrices_for_step0(which)
    dist, near, zones, rows, wd, rates = [], [], [], [], [], []
    for name, (calyx, X) in mats.items():
        A = X.to_numpy(dtype=float)
        D, _ = calyx_distances(calyx)
        _, types = counted_matrix(calyx)
        _, W = model_kcs(calyx)
        t = distance_table(A, D)
        t.insert(0, 'matrix', name)
        t.insert(0, 'calyx', calyx)
        dist.append(t)
        near.append(dict(calyx=calyx, matrix=name, **near_summary(A, D)))
        for z in zone_summary(A, zone_labels(calyx, list(X.index))):
            zones.append(dict(calyx=calyx, matrix=name, **z))
        mt = E144.matrix_table(name, X, W, types.reindex(X.index).to_numpy(dtype=object))
        row = dict(calyx=calyx, **density_row(A))
        rows.append(dict(row, **{k: v for k, v in mt.items() if k not in row}))
        if name in CALYCES:
            wd.append(dict(calyx=calyx, matrix=name, **weight_distance(A, D)))
            r = contact_rates(A, D)
            r.insert(0, 'block', 'all')
            r.insert(0, 'calyx', calyx)
            rates.append(r)
            ty = types.reindex(X.index).to_numpy(dtype=object)
            for (a, c), v in block_rates(A, D, ty).items():
                rb = contact_rates(A, D, rows=ty == a, cols=ty == c)
                rb.insert(0, 'block', f'{TYPE_COL[a]}_from_{TYPE_COL[c]}')
                rb.insert(0, 'calyx', calyx)
                rates.append(rb)
    out = dict(distance=pd.concat(dist, ignore_index=True), near=pd.DataFrame(near), zones=pd.DataFrame(zones),
               matrices=pd.DataFrame(rows))
    if wd:
        out['weight_distance'] = pd.DataFrame(wd)
        out['rates'] = pd.concat(rates, ignore_index=True)
    return out


def builders_table() -> pd.DataFrame:
    """Each built matrix's record (`build_matrix`), one row each."""
    return pd.DataFrame([build_matrix(k)[1] for k in BUILT_KEYS + TABLE_ONLY_KEYS])


def _f(x, sp: str = '.3f') -> str:
    try:
        return '' if x is None or (isinstance(x, float) and not np.isfinite(x)) else format(float(x), sp)
    except (TypeError, ValueError):
        return str(x)


MATRIX_NAMES: Dict[str, str] = {
    'H': 'hemibrain, counted', 'H-SH': 'hemibrain, shuffled within type pairs (saved, x3.24)',
    'H-DA0': 'hemibrain, DA seed 0', 'H-DA1': 'hemibrain, DA seed 1', 'H-ZP0': 'hemibrain, ZP seed 0',
    'H-ZP1': 'hemibrain, ZP seed 1', 'H-NN0': 'hemibrain, NN (table only)', 'L': 'male left, counted',
    'L-KD': "male left, the hemibrain's density", 'L-KS': "male left, the hemibrain's type-pair shares",
    'R': 'male right, counted', 'R-KD': "male right, the hemibrain's density",
    'R-KS': "male right, the hemibrain's type-pair shares"}


def step0_markdown(t: Mapping[str, pd.DataFrame]) -> str:
    """step0_table.md: the weight by distance and by zone cell, the density and shares by pair of KC types, and E144's
    statistics, matrices across (statistic down the first column)."""
    L: List[str] = ['# E167 step 0', '']
    near = t['near'].set_index('matrix')
    zones = t['zones']
    mats = t['matrices'].set_index('matrix')
    names = [k for k in MATRIX_NAMES if k in near.index]
    head = '| statistic | ' + ' | '.join(MATRIX_NAMES[k] for k in names) + ' |'
    sep = '|---|' + '---:|' * len(names)
    L += ['## The weight between near KCs (distance: the smallest between their claws\' places, um)', '', head, sep]
    for u in NEAR_UM:
        L.append(f'| weight within {u:g} um (share of the total) | '
                 + ' | '.join(_f(near.loc[k, f'weight_within_{u:g}um']) for k in names) + ' |')
        L.append(f'| pairs within {u:g} um (share of pairs) | '
                 + ' | '.join(_f(near.loc[k, f'pairs_within_{u:g}um']) for k in names) + ' |')
    L.append('| weight-weighted mean distance over the pairs\' mean | '
             + ' | '.join(_f(near.loc[k, 'mean_distance_ratio']) for k in names) + ' |')
    L.append('| median distance of the contacts (um) | '
             + ' | '.join(_f(near.loc[k, 'median_distance_contacts'], '.2f') for k in names) + ' |')
    L.append('')
    L += ['## The weight within a zone (share of the total, over the share of pairs: 1 is no preference)', '', head, sep]
    for r in ZONE_RELATIONS:
        z = zones[zones.relation == r].set_index('matrix')
        if not len(z):
            continue
        L.append(f'| same {r.replace("zone_", "")}: weight share | ' + ' | '.join(
            _f(z.loc[k, 'weight_share']) if k in z.index else '' for k in names) + ' |')
        L.append(f'| same {r.replace("zone_", "")}: over the pair share | ' + ' | '.join(
            _f(z.loc[k, 'ratio']) if k in z.index else '' for k in names) + ' |')
    L.append('')
    from experiments.E144_a1_malecns_calyces import MATRIX_ROWS
    L += ['## Density, shares by pair of KC types and E144\'s step-0 statistics (mean row sum 1)', '', head, sep]
    L.append('| density (nonzero entries over ordered pairs) | '
             + ' | '.join(_f(mats.loc[k, 'density'], '.5f') for k in names) + ' |')
    for col, lab, sp in MATRIX_ROWS:
        if col in mats.columns:
            L.append(f'| {lab} | ' + ' | '.join(_f(mats.loc[k, col], sp) for k in names) + ' |')
    L.append('')
    if 'weight_distance' in t:
        wd = t['weight_distance'].set_index('calyx')
        L += ['## Whether a contact\'s weight follows the distance (counted matrices)', '',
              '| statistic | ' + ' | '.join(wd.index) + ' |', '|---|' + '---:|' * len(wd)]
        for col, lab in (('spearman_all', 'Spearman, weight against distance, all contacts'),
                         ('spearman_rows_mean', 'the same within rows, mean'),
                         ('spearman_rows_median', 'the same within rows, median'),
                         ('modal_weight_share', 'contacts at the modal weight (one synapse)')):
            L.append(f'| {lab} | ' + ' | '.join(_f(wd.loc[c, col]) for c in wd.index) + ' |')
        L.append('')
    if 'distance' in t:
        d = t['distance']
        cnt = d[d.matrix.isin(list(CALYCES))]
        L += ['## The counted matrices\' rate of contact by distance', '',
              '| distance (um) | ' + ' | '.join(f'{c}: pairs / rate / weight' for c in CALYCES) + ' |',
              '|---|' + '---:|' * len(CALYCES)]
        for lo in sorted(set(cnt.bin_lo)):
            cells = []
            for c in CALYCES:
                r = cnt[(cnt.matrix == c) & (cnt.bin_lo == lo)].iloc[0]
                cells.append(f'{r.pair_share:.3f} / {r.rate:.4f} / {r.weight_share:.3f}')
            hi = cnt[cnt.bin_lo == lo].bin_hi.iloc[0]
            L.append(f'| {lo:g} to {hi:g} | ' + ' | '.join(cells) + ' |')
        L.append('')
    return '\n'.join(L) + '\n'


def part_step0(which: str = 'counted') -> dict:
    """Step 0 (no simulation): step0_<table>_<which>.csv for each of `step0_tables(which)`, with 'built' also the
    builders' records (step0_builders.csv) and the built matrices written to outputs/.../matrices/; step0.json (each
    part's time, host, commits and tables, and with 'built' each built matrix's sha256) and step0_table_<which>.md."""
    t0 = time.time()
    t = step0_tables(which)
    for k, df in t.items():
        _write_csv(df, f'step0_{k}_{which}.csv')
    rec = _read_json(results_dir() / 'step0.json')
    part = dict(time=_now(), host=_host(), seconds=round(time.time() - t0, 1), commits=commits(),
                tables=[f'step0_{k}_{which}.csv' for k in t])
    if which == 'built':
        b = builders_table()
        _write_csv(b, 'step0_builders.csv')
        part['tables'].append('step0_builders.csv')
        part['matrices'] = {r['key']: r['sha256'] for r in b.to_dict('records')}
        part['matrix_files'] = write_matrices(BUILT_KEYS + TABLE_ONLY_KEYS)
    part['kcs_at_kc_place'] = {c: [int(k) for k in calyx_distances(c)[1]] for c in CALYCES}
    rec[which] = part
    _write_json(results_dir() / 'step0.json', rec)
    md = step0_markdown(t)
    (results_dir() / f'step0_table_{which}.md').write_text(md)
    print(md, flush=True)
    return part


# ---------------------------------------------------------------------------
# the rules, the classes and the lock

DA_RULE: Dict[str, object] = dict(
    distance=("the smallest distance between two KCs' claws' places (E160's kc_places: a claw's place the centroid of its "
              "PN->KC synapses; 8 nm voxels x 0.008 um), symmetric; a KC without a placed claw (on the hemibrain one, "
              "332003899, whose PN->KC synapses carry no claw label) takes its KC place (the centroid of its PN->KC "
              "synapses) as its one claw place"),
    bins_um=list(DA_EDGES_UM),
    bins_reason=("0.5 um bins to 10 um, 1 um to 20 um, then 20 to 25, 25 to 30 and beyond: step 0's counted tables put "
                 "half of each matrix's contacts within about 3.5 to 4 um and 95 % within about 8.5 to 9 um, with the "
                 "rate of contact falling about fifty-fold from below 1 um to 10 to 15 um"),
    rate=("the counted matrix's share of ordered KC pairs (receiver, sender; the diagonal excluded) with a nonzero entry, "
          "per distance bin, over all pairs (no KC type used)"),
    partners=("each receiving KC draws as many senders as it has partners in the counted matrix, without replacement "
              "among all other KCs, with probability proportional to the rate of the sender's distance bin "
              "(numpy default_rng([seed, 1]), receivers in the matrix's order)"),
    weights=("the receiving KC's own nonzero weights, given to its drawn senders in a random order: step 0 finds no "
             "relation of a contact's weight to the distance (Spearman over all contacts and within rows within 0.05 "
             "of 0 on all three calyces; most contacts are one synapse), so the weights are not ranked by distance"),
    keeps="every row's weights (so its sum and its number of partners) and the density; not the columns, the "
          "reciprocity or the shares by pair of KC types",
    nearest_neighbour="NN (each KC's nearest KCs as its partners, its weights in a random order) gets a step-0 table "
                      "only and no read (ruling 3)")
ZP_RULE: Dict[str, object] = dict(
    cell="E160's zone_radial (core, middle, shell) crossed with zone_sector (a2_pos, a3_pos, a2_neg, a3_neg) of the "
         "hemibrain's zones_hemibrain.parquet: 12 cells",
    permutation=("one permutation of the sending KCs (the matrix's columns) within each (cell, KC type) group, numpy "
                 "default_rng([seed, 2]) over the groups in sorted order; each receiver's row is kept, its weights "
                 "moving with their senders"),
    self_contacts=("a receiver that would receive from itself has the sender landing on it swapped with another sender "
                   "of the same group, drawn at random among those whose swap leaves no self-contact, until none is "
                   "left (counted in the builders' records)"),
    keeps="every row's weights, each sender's column of weights (moved to another KC of its cell and type), the shares "
          "by pair of KC types and by pair of cells, and the density; not who contacts whom, nor the reciprocity")
KD_RULE: Dict[str, object] = dict(
    donor="the hemibrain with 'argmax' claws (E133's donor; the same KCs, order and matrix as the family's 'first')",
    counts=("each KC's number of KC-KC inputs (its row's nonzero entries) becomes the donor's at its rank within type "
            "(E133's rank_match; default_rng([0, 3, type index]) over the sorted types for the ties)"),
    added=("a KC that gains draws its added senders among the KCs not yet its partners (itself excluded), without "
           "replacement, with probability proportional to the calyx's own rate of contact in their distance bin (DA's "
           "bins) within the pair (its type, the sender's type); each added entry takes a weight drawn at random from "
           "the calyx's own nonzero weights of that pair of types (default_rng([0, 3, 100]))"),
    dropped="a KC that loses drops that many of its partners, drawn uniformly at random (the same generator)",
    renormalized=("each block (receiving type, sending type) scaled to the calyx's own summed weight of the block, "
                  "then the matrix by one factor to its own summed weight (mean row sum 1)"),
    judgments=("ruling 5 does not say which partners a losing KC drops or what weight an added partner takes: the "
               "narrowest reading is taken (dropped at random; added weights the calyx's own for the pair of types), "
               "each recorded in the builders' records"))
KS_RULE = ("E133's arm K (E133_builders.kckc_blocks) with the hemibrain ('argmax') as the donor: each block (receiving "
           "type, sending type) of the calyx's matrix scaled by the donor's share of the summed weight over the "
           "calyx's, then the matrix to the calyx's summed weight; an empty block stays empty")

CLASSES: Dict[str, str] = {
    'e136': ("E141's score on the hemibrain: E136's classes with E139's price, each form at each dose against the "
             "unrefitted family on T (P3, P4, M2, M3) against the held-out half of the flies, the spreads over the "
             "family's eight wirings, rule 3's guard on every view; no class for a read whose holds fail or that "
             "leaves a realism band."),
    'against_counted': ("Each hemibrain form against the counted matrix at the same dose (E139's B at x1, E141's D1.8 "
                        "and D5.8), as E141's comparisons with A1: the megamat stage error, each held-out panel of the "
                        "class (better or worse than the counted matrix by more than the family's spread) and the "
                        "price on the APL effect."),
    'male': ("E144's score on the male calyces: each feature at each dose against the calyx's own family on the same "
             "wiring and against the calyx's own matrix at the same dose (E144's D1.8 and D5.8) on its four wirings; a "
             "calyx's bar twice the standard error of a change over its four wirings; the spreads the hemibrain "
             "family's (E136's), the calyx's own beside."),
    'near_tie': ('Ruling 7: a class is a near-tie when the margin that decides it is under the standard error of that '
                 "change over the four wirings; the share of E143's resamples that give the class goes beside."),
    'not_told_apart': ("Ruling 7: a form and the counted matrix whose classes differ at a dose, while every panel's "
                       "difference between them is inside that panel's spread, are 'not told apart' there (E141's "
                       'table of each arm against A1).'),
    'decides': ("Ruling 7: (a) and (b) need x5.83, where the counted matrix's hold has margin (+0.029 against a spread "
                'of 0.051 at the APL16 somata with APL on); x1.8 alone decides nothing.'),
    'carries_a_hold': ('Ruling 8: the calyx with the moved feature holds, beyond a near-tie, at a dose where its own '
                       'matrix does not: the left at x1.8 and x5.83, the right at x1.8; at the right\'s x5.83 the own '
                       'matrix already holds by 0.001, so only the difference from it is read there.'),
    'no_class': ("Ruling 8 and E144: a read whose hold fails at a bound gets no class (the left's x5.83 on its real "
                 'wiring is likely to be one); no class for a wiring outside a realism band.'),
    'saved_shuffle': ("Ruling 9: E141's shuffle within type pairs (S, at the summed weight of x3.24) stays beside with "
                      'no new read; place and each KC\'s own amount are confounded as designed; if (a) comes out, hal '
                      'raises the amount-kept shuffle (E123\'s form) with Tom.'),
}
OUTCOMES: Dict[str, str] = {
    'a': ('Distance alone holds where the matrix holds: the hold needs place, and a carrier would be any inhibition '
          "among neighbours; or it needs each KC's own amount, which both new forms keep and the saved shuffle does "
          'not.'),
    'b': 'Only the counted matrix holds: it needs who contacts whom.',
    'c': 'A moved feature carries a hold into a male calyx: that feature is what a carrier must have.',
    'd': 'Nothing holds beyond a near-tie: the lead closes as megamat\'s flies can read it.',
    'rule': 'Step 1 gives (a), (b) or neither; step 2 gives (c) or not; (d) applies if no hold in either step is beyond '
            'a near-tie.',
}
REALISM = ('Reported, not optimized: the four bands for every form, dose and wiring, any flag posted as "Realism flag:". '
           'Named in advance as hard to defend: at x5.83 the KC-KC scale reaches 134 to 269 on the hemibrain\'s wirings '
           'against the family\'s 23 to 46 (E141); on the right calyx 150.7 against 25.8, on the left 45.0 against 7.7 '
           '(E144). The saved shuffle left the response-rate-rho band on one wiring (E141); the new forms may do the '
           'same. A matrix by distance alone is a construction, not a claim about synapses.')
MUST_NOT = ('Not a fit and not a search: no dose beyond the three is read on the hemibrain, and none beyond 5.83 times a '
            "calyx's own scale anywhere; no measure, gate, yardstick or class of record changes; no form becomes a base; "
            "no olfsysm change without Yang's word; nothing chosen from E138's regression's classes or readings.")


def rulings_text() -> str:
    """notes/E167_rulings.md in the shared directory, verbatim."""
    return (H.shared_dir() / RULINGS_NOTE).read_text()


def prediction_text(text: Optional[str] = None) -> str:
    """Ruling 10 of notes/E167_rulings.md, verbatim (its numbered item): the committed prediction."""
    text = rulings_text() if text is None else text
    lines = text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith('10. '))
    end = next((i for i in range(start + 1, len(lines)) if lines[i] and not lines[i].startswith(' ')), len(lines))
    return '\n'.join(lines[start:end]).strip()


def base_points() -> dict:
    """The base points: the hemibrain's (E141's: the normalization at RUNG, APL->bouton at x APLPN, each T wiring's
    held megamat point, E136's `start_params`), the male calyces' (E144's settings D1.8 and D5.8 from E130's counted
    fits, recorded in E144's lock)."""
    from experiments import E141_kckc_rise_forms as E141
    e144 = json.loads((H.HERE / 'experiments' / 'E144_lock.json').read_text())
    return dict(
        hemibrain=dict(rung=RUNG, aplpn=APLPN, pn_terms=E141.pn_terms(),
                       z={d: dict(aplpn=float(np.log(APLPN)), kckc=float(np.log(f))) for d, f in DOSES.items()},
                       start="each T wiring's held megamat point (E136's start_params); both rates held at each panel's "
                             "operating point (E136's read_targets) by E136's hold_at",
                       counted_reads=dict(D1='E139 B_inhadd1000', **{d: f'E141 {d}_inhadd1000' for d in ('D1.8', 'D5.8')}),
                       saved_shuffle='E141 S_inhadd1000 (x3.24)'),
        male=dict(settings={d: e144['definitions']['settings'][d] for d in ('D1.8', 'D5.8')},
                  fits={c: e144['fits'][c] for c in MALE}, e144_lock_sha256=sha256_file(H.HERE / 'experiments' /
                                                                                         'E144_lock.json'),
                  start="E144's setting_params (the calyx's fit's absolute parameters with the setting's factors); "
                        "both rates held by E144's hold_point at E144's read_targets",
                  counted_reads={d: f'E144 <calyx>_{d}' for d in ('D1.8', 'D5.8')}))


def lock_files() -> Dict[str, Path]:
    """The files the lock records by sha256."""
    from experiments import E160_calyx_zones as Z
    r = H.shared_dir() / 'results'
    files = {'rulings_note': H.shared_dir() / RULINGS_NOTE,
             'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
             'e144_lock': H.HERE / 'experiments' / 'E144_lock.json',
             'e160_lock': H.HERE / 'experiments' / 'E160_lock.json',
             'e160_frames': r / 'E160_coresponders' / 'part_z_frames.json',
             'step0_json': results_dir() / 'step0.json'}
    for c in CALYCES:
        files[f'zones_{c}'] = zone_file(c)
    for k, p in Z.input_files().items():
        files[f'e160_input_{k}'] = p
    return files


def lock_contents() -> dict:
    """The lock's contents (`write_lock`): step 0's two parts must be written, and every built matrix's sha256 now the
    one step 0 recorded."""
    s0 = _read_json(results_dir() / 'step0.json')
    if 'counted' not in s0 or 'built' not in s0:
        raise RuntimeError('step 0 (--which counted, then --which built) comes before the lock')
    mats = {}
    for k in BUILT_KEYS:
        X, rec = build_matrix(k)
        if rec['sha256'] != s0['built']['matrices'].get(k):
            raise RuntimeError(f"{k}: the built matrix differs from step 0's")
        mats[k] = {kk: v for kk, v in rec.items() if kk != 'key'}
    for c in CALYCES:
        mats[c] = dict(calyx=c, sha256=matrix_sha256(counted_matrix(c)[0]), counted=True)
    text = rulings_text()
    reads = planned_reads(('1', '2'))
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, entry=ENTRY, script=SCRIPT, host=_host(), time=_now(),
        commits=commits(), files={k: file_record(v) for k, v in lock_files().items()},
        rulings=dict(source=RULINGS_NOTE, sha256=hashlib.sha256(text.encode()).hexdigest(), text=text,
                     applied={'1': 'READS: 40 on the hemibrain (DA and ZP, seed 0 at x1, x1.8, x5.83, seed 1 at x1.8, '
                                     'x5.83, on four wirings), 32 on the male calyces; a read is one form at one dose '
                                     'on one wiring over the four inputs',
                              '2': "the hemibrain at E141's base point on T; the male calyces at E144's D1.8 and D5.8 "
                                   "(from setting B) on the real wiring and P1 to P3; x3.24 not read",
                              '3': 'DA_RULE (fixed after step 0\'s counted tables); NN a step-0 table only',
                              '4': 'ZP_RULE', '5': 'KD_RULE', '6': "step 0's built tables (step0_*_built.csv)",
                              '7': "CLASSES['near_tie'], ['not_told_apart'], ['decides']",
                              '8': "CLASSES['carries_a_hold'], ['no_class']", '9': "CLASSES['saved_shuffle']",
                              '10': 'prediction (verbatim, before any read)'}),
        arms={a.name: dict(asdict(a), factor=a.factor, matrix=a.matrix_key, label=FORM_LABELS[a.form],
                           wirings=list(wirings_of(a.name))) for a in ARMS.values()},
        doses=DOSES, panels=list(PANELS), wirings=dict(hemibrain=list(HEMI_WIRINGS), male=list(MALE_WIRINGS)),
        base_points=base_points(),
        reads=dict(n=len(reads), n_points=len(reads) * len(PANELS),
                   by_step={s: len(planned_reads((s,))) for s in ('1', '2')},
                   list=[dict(index=i, arm=a, wiring=w, points=[point_tag(p) for p in read_points(a, w)])
                         for i, (a, w) in enumerate(reads)]),
        rules=dict(DA=DA_RULE, ZP=ZP_RULE, KD=KD_RULE, KS=KS_RULE),
        matrices=mats,
        identity=dict(defaults={c: dict(zip(('dose', 'wiring', 'panel'), v)) for c, v in IDENTITY_DEFAULTS.items()},
                      rule=("the calyx's counted matrix through this module's read path (H: E136's read_at with the "
                            "matrix as `_wKCKC` of an arm of its own; L, R: E144's hold_point and build with the "
                            "tables' matrix replaced) against the saved read of E141 (H) or E144 (L, R) at the same "
                            'dose, wiring and panel: 0 differing spike counts and responses in both conditions; a '
                            "calyx's reads wait on its identity")),
        classes=CLASSES, outcomes=OUTCOMES, prediction=dict(source=f'{RULINGS_NOTE}, ruling 10, verbatim',
                                                            text=prediction_text(text)),
        realism=REALISM, must_not=MUST_NOT,
        step0=dict(written={k: s0[k].get('time') for k in ('counted', 'built')},
                   tables=sorted(set(s0['counted']['tables']) | set(s0['built']['tables']))),
    )


def write_lock() -> dict:
    """The lock (`lock_contents`), written to experiments/E167_lock.json and results/.../lock.json with the same bytes;
    commit the first before any identity or read. PermissionError if any read, claim or identity exists."""
    started = [p for p in (results_dir() / 'claims', results_dir() / 'identity' / 'claims')
               if p.exists() and any(p.iterdir())]
    if started or len(reads_table()):
        raise PermissionError(f'reads or identities have begun ({started}): the lock comes before any')
    rec = lock_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(txt)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    print(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {sha256_file(LOCK_COPY)}); commit '
          f'{LOCK_COPY.relative_to(H.HERE)} before any identity or read', flush=True)
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: experiments/E167_lock.json committed with no uncommitted change (unless not `check_git`)
    and the same bytes as results/.../lock.json; PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the reads

def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv under `root` (default results_dir()), the last row per tag."""
    root = results_dir() if root is None else Path(root)
    fs = [pd.read_csv(f) for f in sorted(root.glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read_extra(arm: str, lock: Optional[Mapping] = None) -> dict:
    """The fields a point records beside the path's (in its row and its run's info)."""
    a = ARMS[arm]
    sha = (lock or {}).get('matrices', {}).get(a.matrix_key, {}).get('sha256') if lock else None
    rec = dict(variant=arm, calyx=a.calyx, form=a.form, draw=a.seed, dose=a.dose, matrix=a.matrix_key,
               matrix_sha256=sha, lock_sha256=(lock or {}).get('sha256'))
    if a.calyx == 'H':
        # the male calyces' setting fields (rung, factors, the absolute KC-KC scale) are E144's (`read_male`)
        rec.update(kckc_factor=a.factor, rung=RUNG, aplpn_factor=APLPN)
    return rec


def hemi_arm(name: str, M: pd.DataFrame, label: str):
    """An E136 `Arm` (for E136's `extra_arms`) of a matrix on the hemibrain: A0's searched coordinates, the base
    point's normalization (E141's `pn_terms`) and the matrix as `_wKCKC` (E141's 'matrix' form)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E141_kckc_rise_forms as E141
    return F.Arm(name, label, tuple(F.ARMS['A0'].searched), dict(E141.pn_terms(), _wKCKC=M))


def hemi_z(dose: str) -> Dict[str, float]:
    """A dose's coordinates on the hemibrain (E141's `arm_z` of a form): APL->bouton at x APLPN and the KC-KC scale at
    x the dose, as log factors of each wiring's held megamat point."""
    return dict(aplpn=float(np.log(APLPN)), kckc=float(np.log(DOSES[dose])))


def read_hemibrain(tag: str, name: str, M: pd.DataFrame, dose: str, wiring: str, panel: str, lane: str, root: Path,
                   dirs: Sequence[Path], extra: Mapping, reclaim: bool = False, done: Optional[set] = None
                   ) -> Optional[dict]:
    """One hemibrain point on E141's read path for a form: E136's `read_at` of an arm of its own (`hemi_arm`: the base
    point's normalization and `M` as `_wKCKC`) at `hemi_z(dose)` on the wiring and panel, both rates held at the
    panel's operating point, claimed under `root`, saved in `dirs`, its row in <root>/reads_<host>_<lane>.csv (with
    `extra`'s fields and the normalization's terms, as E141's forms record them)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E141_kckc_rise_forms as E141
    with F.extra_arms(hemi_arm(name, M, FORM_LABELS.get(ARMS[name].form, name) if name in ARMS else name)):
        return F.read_at(tag, name, hemi_z(dose), wiring, panel, None, lane, root, list(dirs), reclaim=reclaim,
                         done=done, extra=dict(extra, **E141.pn_terms()), label='E167', script=SCRIPT)


@contextlib.contextmanager
def kckc_override(calyx: str, M: pd.DataFrame, source: str):
    """For the block, E144's `tables` of `calyx` hold `M` as their KC-KC matrix (meta's kckc_sha256 and kckc_source
    set), so that E144's `hold_point`, `build_simulator` and `build` pass it as `_wKCKC`; RuntimeError unless `M` is
    indexed as the tables' own matrix, which must be this module's counted matrix of the calyx bit for bit."""
    from experiments import E133_builders as B
    from experiments import E144_a1_malecns_calyces as E144
    orig = E144.tables
    own, _ = counted_matrix(calyx)

    def patched(c, w):
        T = orig(c, w)
        if c != calyx:
            return T
        if not B._same(T['kckc'], own):
            raise RuntimeError(f"{calyx} {w}: the tables' matrix is not the counted matrix the builders took")
        if not (M.index.equals(T['kckc'].index) and M.columns.equals(T['kckc'].columns)):
            raise RuntimeError(f'{calyx}: the built matrix is not indexed as the tables\' own')
        meta = dict(T['meta'], kckc_sha256=matrix_sha256(M), kckc_source=source)
        return dict(T, kckc=M, meta=meta)

    E144.tables = patched
    try:
        yield
    finally:
        E144.tables = orig


def read_male(tag: str, calyx: str, M: pd.DataFrame, source: str, dose: str, wiring: str, panel: str, lane: str,
              root: Path, dirs: Sequence[Path], extra: Mapping, reclaim: bool = False, done: Optional[set] = None
              ) -> Optional[dict]:
    """One male point on E144's read path (`E144.read_point`'s steps) with the calyx's matrix replaced by `M`
    (`kckc_override`): claimed under `root`, held (E144's `hold_point` of setting `dose` on the calyx, wiring and
    panel), built again at the held parameters (E144's `build`) and run with every stage saved (E134's `run_stages`),
    which must give the hold's outputs exactly; saved in `dirs`, its row in <root>/reads_<host>_<lane>.csv and its
    provenance in <root>/provenance_read_<host>_<lane>.json. The claim is released on failure."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E144_a1_malecns_calyces as E144
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    root = Path(root)
    if done is not None and tag in done:
        return None
    if not B.claim(tag, lane, reclaim, root=root):
        print(f'E167 {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    try:
        pt = E144.Point(calyx, dose, wiring, panel)
        with kckc_override(calyx, M, source):
            lk = R.require_lock()
            h = E144.hold_point(pt, lk)
            hold, kws, orn = h['hold'], h['kws'], h['orn']
            t_off, t_on, f_off, f_on = h['targets']
            p, poff = dict(hold['params']), dict(hold['params_off'])
            built = E144.build(calyx, wiring, panel, p, kws or None, orn=orn)
        if built.info.get('kckc_sha256') != matrix_sha256(M):
            raise RuntimeError(f"{tag}: the built model's matrix is not the one given")
        out = B.run_stages(B.Point(panel, 'read', E144.run_wiring(calyx, wiring)), built, p, poff)
        for c in ('on', 'off'):
            if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
                raise RuntimeError(f"{tag} {c}: the saved run differs from the hold's outputs")
        extra = dict(E144.read_extra(pt), **extra)
        info = dict(model=B.FAMILY, wiring=E144.run_wiring(calyx, wiring), panel=panel, reading='read',
                    arm=extra.get('variant', tag.split('_')[0]), params=p, params_off=poff, start=h['start'],
                    pn_kws=kws, tag=tag, targets=dict(on=t_on, off=t_off, frac_on=f_on, frac_off=f_off),
                    host=_host(), lane=lane, time=_now(), **extra)
        R.save_step3_run(tag, out, built.meta, built.orn, info, list(dirs))
        rr = {}
        for c in ('on', 'off'):
            r = out[c]['responses'].to_numpy(dtype=float) > 0.5
            rr.update({f'n_{c}': int(r.sum()), f'rate_{c}': float(r.mean()),
                       f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
        row = dict(tag=tag, panel=panel, wiring=wiring, half='held' if panel == 'megamat' else None, **extra,
                   **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()},
                   **{f'start_{k}': float(v) for k, v in h['start'].items()},
                   **{k: float(v) for k, v in kws.items()}, **rr,
                   target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
                   thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
                   at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'], seconds=round(time.time() - t0, 1),
                   host=_host(), lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
                   input_sha256=frame_sha256(built.orn), **F._commits())
        F._append_row(root / f'reads_{_host()}_{lane}.csv', row)
        prov_path = root / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['lock_sha256'] = extra.get('lock_sha256')
        prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                                   params=p, params_off=poff, start=h['start'], kws=kws, hold_kws=hold.get('kws'),
                                   history=hold.get('history'), model=H.model_provenance(orn_deltas=built.orn))
        _write_json(prov_path, prov)
        print(f"E167 {tag}: {row['seconds']:.0f} s, rate on {rr['rate_on']:.4f} / off {rr['rate_off']:.4f} "
              f"(targets {f_on:.4f} / {f_off:.4f}), thr x{hold['thr_factor']:.4f}, APL x{hold['apl_factor']:.4f}",
              flush=True)
        del out, built, h, hold
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=root)
        raise


def read_point(pt: Point, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None
               ) -> Optional[dict]:
    """One point of a read (claimed under results_dir()/claims/<tag>/; None if done or claimed elsewhere): a hemibrain
    arm on E141's read path (`read_hemibrain`), a male arm on E144's with the calyx's matrix replaced (`read_male`),
    the arm's matrix checked against the lock's sha256 (`arm_matrix`). The lock's sha256 goes in the row, the run's
    info and the lane's provenance."""
    a = ARMS[pt.arm]
    tag = point_tag(pt)
    if done is not None and tag in done:
        return None
    M = arm_matrix(pt.arm, lock)
    extra = read_extra(pt.arm, lock)
    if a.calyx == 'H':
        row = read_hemibrain(tag, pt.arm, M, a.dose, pt.wiring, pt.panel, lane, results_dir(), read_dirs(), extra,
                             reclaim, done)
        if row is not None:
            prov_path = results_dir() / f'provenance_read_{_host()}_{lane}.json'
            prov = _read_json(prov_path)
            if prov:
                prov['lock_sha256'] = lock.get('sha256')
                _write_json(prov_path, prov)
        return row
    return read_male(tag, a.calyx, M, f'E167 {a.matrix_key} ({FORM_LABELS[a.form]})', a.dose, pt.wiring, pt.panel,
                     lane, results_dir(), read_dirs(), extra, reclaim, done)


# ---------------------------------------------------------------------------
# the identity

def identity_root() -> Path:
    d = results_dir() / 'identity'
    d.mkdir(parents=True, exist_ok=True)
    return d


def identity_tag(calyx: str, dose: str, wiring: str, panel: str) -> str:
    return f'ID{calyx}-{dose}_{panel}_{wiring}'


def saved_reference(calyx: str, dose: str, wiring: str, panel: str):
    """The saved read the identity compares with: E141's '<dose>_inhadd1000_<panel>_<wiring>' (H) or E144's
    '<calyx>_<dose>_<panel>_<wiring>' (L, R), from their read folders."""
    from kcq import stage_readings as R
    if calyx == 'H':
        from experiments import E141_kckc_rise_forms as E141
        return R.load_step3_run(f'{dose}_inhadd1000_{panel}_{wiring}', dirs=E141.read_dirs())
    from experiments import E144_a1_malecns_calyces as E144
    return R.load_step3_run(f'{calyx}_{dose}_{panel}_{wiring}', dirs=E144.read_dirs())


def identity_compare(tag: str, ref, dirs: Sequence[Path]) -> dict:
    """The identity's run against the saved read: per condition the differing spike counts and responses (-1 if the
    shapes or indices differ), and the held parameters of both."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    run = R.load_step3_run(tag, dirs=list(dirs))
    rec = dict(tag=tag, reference=ref.tag)
    ok = True
    for c in R.CONDITIONS:
        a, b = run.conditions[c], ref.conditions[c]
        ds = B._differ(H.abbrev_columns(a['spike_counts']), H.abbrev_columns(b['spike_counts']))
        dr = B._differ(H.abbrev_columns(a['responses']), H.abbrev_columns(b['responses']))
        rec[f'{c}_counts_differ'], rec[f'{c}_responses_differ'] = ds, dr
        ok = ok and ds == 0 and dr == 0
    rec['params'] = run.info.get('params')
    rec['params_reference'] = ref.info.get('params')
    rec['passes'] = bool(ok)
    return rec


def part_identity(calyx: str, lane: str, dose: Optional[str] = None, wiring: Optional[str] = None,
                  panel: Optional[str] = None, reclaim: bool = False, check_lock: bool = True) -> dict:
    """The identity of a calyx (a simulation): its counted matrix through this module's read path (H: `read_hemibrain`
    with the counted matrix as `_wKCKC`; L, R: `read_male` with the tables' own matrix) at `dose` on `wiring` and
    `panel` (default IDENTITY_DEFAULTS), claimed and saved under results/.../identity/ (runs in
    outputs/.../identity/), against the saved read of the same point (`saved_reference`): 0 differing spike counts and
    responses in both conditions. Recorded in identity.json under the calyx; returns its record."""
    lock = require_lock() if check_lock else {}
    d0, w0, p0 = IDENTITY_DEFAULTS[calyx]
    dose, wiring, panel = dose or d0, wiring or w0, panel or p0
    tag = identity_tag(calyx, dose, wiring, panel)
    root, dirs = identity_root(), [local_dir('identity')]
    M, _ = counted_matrix(calyx)
    extra = dict(variant=f'ID{calyx}-{dose}', calyx=calyx, form='counted', dose=dose, matrix=calyx,
                 matrix_sha256=matrix_sha256(M), lock_sha256=lock.get('sha256'))
    if calyx == 'H':
        extra.update(kckc_factor=DOSES[dose], rung=RUNG, aplpn_factor=APLPN)
    if calyx == 'H':
        read_hemibrain(tag, f'ID{calyx}-{dose}', M, dose, wiring, panel, lane, root, dirs, extra, reclaim)
    else:
        read_male(tag, calyx, M, f'E167 identity: the calyx\'s own matrix', dose, wiring, panel, lane, root, dirs,
                  extra, reclaim)
    rec = identity_compare(tag, saved_reference(calyx, dose, wiring, panel), dirs)
    rec.update(calyx=calyx, dose=dose, wiring=wiring, panel=panel, host=_host(), lane=lane, time=_now(),
               lock_sha256=lock.get('sha256'), commits=commits())
    allrec = _read_json(results_dir() / 'identity.json')
    allrec[calyx] = rec
    _write_json(results_dir() / 'identity.json', allrec)
    print(f"E167 identity {calyx}: {'passes' if rec['passes'] else 'FAILS'} "
          + ', '.join(f"{c} {rec[f'{c}_counts_differ']} counts / {rec[f'{c}_responses_differ']} responses differ"
                      for c in ('on', 'off')), flush=True)
    return rec


def require_identity(calyx: str, lock: Mapping) -> dict:
    """The calyx's passing identity of this lock (identity.json); PermissionError otherwise."""
    rec = _read_json(results_dir() / 'identity.json').get(calyx)
    if not rec or not rec.get('passes'):
        raise PermissionError(f"{calyx}'s identity has not passed (--part identity --calyx {calyx})")
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise PermissionError(f"{calyx}'s identity is of another lock")
    return rec


# ---------------------------------------------------------------------------
# a lane of reads

def parse_indices(specs: Sequence[str], n: int) -> List[int]:
    """Read indices from '<i>' and '<i>-<j>' (inclusive) specs, each in [0, n)."""
    out: List[int] = []
    for s in specs:
        a, sep, b = str(s).partition('-')
        lo, hi = int(a), int(b) if sep else int(a)
        if not (0 <= lo <= hi < n):
            raise ValueError(f'read index {s!r} outside 0 to {n - 1}')
        out += list(range(lo, hi + 1))
    return list(dict.fromkeys(out))


def clean_commits() -> dict:
    """`H.code_commits()` at the start of a lane: RuntimeError unless every checkout is committed and clean (E144's)."""
    from experiments import E144_a1_malecns_calyces as E144
    return E144.clean_commits()


def part_read(lane: str, steps: Sequence[str] = ('1', '2'), reverse: bool = False, reclaim: bool = False,
              indices: Optional[Sequence[str]] = None, reads: Optional[Sequence[str]] = None) -> None:
    """A lane of reads: the reads of `steps` in a forward lane's order (`planned_reads`; reversed with `reverse`), or
    those of the lock's list at `indices` ('<i>' or '<i>-<j>'), or `reads` ('<arm>:<wiring>'); each read's four points
    in PANELS' order, skipping what is done or claimed elsewhere. Refuses unless the lock is committed (`require_lock`),
    every checkout is clean (`clean_commits`) and the identity of each calyx read has passed (`require_identity`);
    before each point no loaded file has changed (E108's `_still_clean`)."""
    from experiments import E108_paa_extrapolation as E108
    from experiments import E136_stage_population_fit as F
    lock = require_lock()
    old = F.MEASURE
    F.set_measure('strength')
    try:
        F.require_gate()
    finally:
        F.set_measure(old)
    allr = [(r['arm'], r['wiring']) for r in lock['reads']['list']]
    if allr != planned_reads(('1', '2')):
        raise RuntimeError("the lock's read list is not the code's")
    if reads:
        todo = []
        for s in reads:
            a, _, w = str(s).partition(':')
            check_read(a, w)
            todo.append((a, w))
    elif indices:
        todo = [allr[i] for i in parse_indices(indices, len(allr))]
    else:
        todo = planned_reads(steps)
    if reverse:
        todo = todo[::-1]
    for c in sorted({ARMS[a].calyx for a, _ in todo}):
        require_identity(c, lock)
    cc = clean_commits()
    for a, w in todo:
        pts = read_points(a, w)
        for pt in (pts[::-1] if reverse else pts):
            E108._still_clean(dict(cc))
            read_point(pt, lane, lock, reclaim, set(reads_table().tag))
            gc.collect()


# ---------------------------------------------------------------------------
# the score (to come) and the archive's table

def part_score() -> dict:
    """The score (no simulation; not written yet): E141's on the hemibrain (each form at each dose against the family
    and against the counted matrix at the same dose, on T against the held-out half; E141's `part_score` with E139's
    `score_sets`), E144's on the male calyces (each feature against the calyx's own family and its own matrix at the same
    dose on its four wirings; experiments/E144_score.py), with CLASSES' near-ties, "not told apart" and "carries a hold"
    (rulings 7, 8), E143's resamples beside, and the outcomes (a) to (d)."""
    raise NotImplementedError("E167's score is written while the reads run")


def variant_kind(pt: Point) -> str:
    """A read's description for the archive's params.csv (ASCII)."""
    a = ARMS[pt.arm]
    where = (f"the hemibrain family ('first' claws) at E141's base point (pn_inhadd {RUNG:g}, APL->bouton x{APLPN:g}), "
             f'wiring {pt.wiring}' if a.calyx == 'H' else
             f"C2's family on {MALE[a.calyx]} (E130's fit), E144's setting {a.dose}, wiring {pt.wiring}")
    draw = f' (draw {a.seed})' if a.form in ('DA', 'ZP') else ''
    return (f'{a.form}{draw}: {FORM_LABELS[a.form]}, at x{a.factor:.4g} of the KC-KC scale, on {where}, read on the '
            f'{pt.panel} input, both response rates held')


PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                               'wKCKC_scale')
# the model's keyword arguments a row takes from its lane's provenance (pn2kc_connections only on the male calyces)
VARIANT_KWS: Tuple[str, ...] = ('kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response', 'one_row_per_claw',
                                'pn_claw_to_apl', 'prat_boutons', 'prat_claws', 'use_connectome_APL_weights',
                                'pn2kc_connections')


def _provenance_points(root: Optional[Path] = None) -> Dict[str, dict]:
    """Per read tag, from every lane's provenance_read_<host>_<lane>.json in `root` (default results_dir()): the
    model's keyword arguments and the wiring's fit."""
    root = Path(root) if root is not None else results_dir()
    out = {}
    for p in sorted(root.glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'))
    return out


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in results_dir(), for the model-output archive's params.csv: one row per read the archive folder
    holds (`arch`, default archive_dir(); <tag>_run.json in read/): the tag, the folder, the arm, calyx, form, draw,
    dose, matrix and its sha256, panel and wiring, a description (`variant_kind`), both conditions' absolute
    parameters ('off_<name>' with APL off), the normalization's terms, the model's keyword arguments (VARIANT_KWS) and
    the wiring's fit from the lane's provenance, and where and when it ran. A run with no provenance point is
    refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    prov = _provenance_points()
    rows, unrecorded = [], []
    for p in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(p.read_text())
        pt = parse_tag(d['tag'])
        a = ARMS[pt.arm]
        pn = d.get('pn_kws') if isinstance(d.get('pn_kws'), dict) else {}
        r = dict(tag=d['tag'], part='read', subdir='read', variant=pt.arm, calyx=a.calyx, form=a.form, draw=a.seed,
                 dose=a.dose, kckc_factor=a.factor, matrix=a.matrix_key, matrix_sha256=d.get('matrix_sha256'),
                 panel=pt.panel, wiring=pt.wiring, kind=variant_kind(pt), model=d.get('model'),
                 pn_inhadd=d.get('pn_inhadd', pn.get('pn_inhadd')), pn_inhsc=d.get('pn_inhsc', pn.get('pn_inhsc')),
                 lock_sha256=d.get('lock_sha256'))
        r.update({k: (d.get('params') or {}).get(k) for k in PARAM_KEYS})
        r.update({f'off_{k}': (d.get('params_off') or {}).get(k) for k in PARAM_KEYS})
        if d['tag'] not in prov:
            unrecorded.append(d['tag'])
            continue
        pv = prov[d['tag']]
        r.update({k: pv['kws'].get(k) for k in VARIANT_KWS})
        r.update(fit_folder=pv['fit_folder'], fit_tag=pv['fit_tag'])
        r.update(host=d.get('host'), lane=d.get('lane'), time=d.get('time'))
        rows.append(r)
    if unrecorded:
        raise ValueError(f'runs with no point in any provenance_read_*.json: {sorted(unrecorded)[:10]} '
                         f'({len(unrecorded)})')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json under {arch / "read"}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.tag[df.tag.duplicated()])}')
    _write_csv(df, 'variants.csv')
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('step0', 'lock', 'identity', 'read', 'score', 'variants'))
    ap.add_argument('--which', default='counted', choices=('counted', 'built'), help='--part step0')
    ap.add_argument('--calyx', choices=CALYCES, help='--part identity')
    ap.add_argument('--dose', choices=tuple(DOSES), help='--part identity (default IDENTITY_DEFAULTS)')
    ap.add_argument('--wiring', help='--part identity (default IDENTITY_DEFAULTS)')
    ap.add_argument('--panel', choices=PANELS, help='--part identity (default IDENTITY_DEFAULTS)')
    ap.add_argument('--step', nargs='+', default=['1', '2'], choices=('1', '2'))
    ap.add_argument('--index', nargs='+', help="--part read: reads of the lock's list ('<i>' or '<i>-<j>')")
    ap.add_argument('--read', nargs='+', help="--part read: reads by name ('<arm>:<wiring>')")
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    if a.part == 'step0':
        print(json.dumps(part_step0(a.which), indent=1, default=_json_default)[:4000])
    elif a.part == 'lock':
        rec = write_lock()
        print(json.dumps({k: rec[k] for k in ('reads', 'matrices')}, default=_json_default)[:2000])
    elif a.part == 'identity':
        if a.calyx is None:
            raise SystemExit('--part identity needs --calyx')
        print(json.dumps(part_identity(a.calyx, a.lane, a.dose, a.wiring, a.panel, a.reclaim), indent=1,
                         default=_json_default))
    elif a.part == 'read':
        part_read(a.lane, a.step, a.reverse, a.reclaim, a.index, a.read)
    elif a.part == 'score':
        print(json.dumps(part_score(), indent=1, default=_json_default))
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()

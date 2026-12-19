#!/usr/bin/env python3
"""E190's amendment a2, the calyx's compartments (experiment_priorities.md E190, amendment a2, applied by atlas
2026-12-18 16:34 on Tom's questions of 2026-12-18 in atlas's terminal; planned by a Fable subagent, claude-fable-5-2,
spawned from atlas 2026-12-18 16:13; the planner's text in the shared directory's notes/E190_amendment_a2_planner.md).
No input factor; no olfsysm change; only Pratyush's hemibrain (the arbor's units, the frame's synapses, the lineages).

APL as the calyx's compartments: each compartment is a set of the hemibrain's 529 APL arbor units, by where the unit's
centroid (pyolfsysm's `load_apl_unit_centroids`) lies in the calyx's own frame (E160's part_z_frames.json, the
hemibrain's centre, axes and scales); medians and terciles by rank, ties by unit ID, so that the parts of a cut differ by
at most one unit. A compartment is the merger of its units (each claw's and bouton's shares of the 529 units summed over
the compartment's units, `merged_tables`), with full coupling within and none between (E185's `set_units` with a zero
coupling on the family's single-APL build, E183's `build_with`; the claws read with their own compartment's inhibition,
`kcq.apl_units.UnitsClawReader`, unchanged). The 529-unit tables are E162's (sha256 c9a20cfb...), the same on every
wiring: a claw keeps its place, and so its compartments, on a re-drawn wiring and takes another bouton.

The contexts ('Z' and the partition's name; E190's Z_CONTEXTS): ZH2 (halves across the second axis), ZQ4 (each half at
its own median along the third axis), ZR3 (terciles of the radial index), ZC12 (each quadrant at its own radial
terciles), ZK64 (each quadrant halved along the first, second, third and first axes), ZH1 (halves along the long axis),
ZL4 (each unit to the lineage whose claws hold most of its shares; read only if each lineage's part holds 0.2 to 0.3 of
the units), and the random partitions ZD<n>r<i> (the units dealt at random into n equal parts, three draws, the seeds in
the lock). Every read in a compartment context holds the family's two response counts (E139's hold, E161's
`hold_arm`) from the family's saved megamat run, with E162's APL-off check, as E190's local contexts.

A compartment gain: one log-gain per compartment at each of four sites (Z_SITES: APL->bouton, bouton->APL, APL->claw,
claw->APL; the four weight arrays), within +-ln 4; a claw's or bouton's log-factor is the mean of the compartments'
log-gains by its shares (`compartment_factor`), the site's factor divided by its mean over the rows with shares, so a
gain common to a site's compartments changes nothing. Gains by compartment are profile files (`write_zprofile`:
compartment, score, site, partition), read in their partition's context or, read back under one APL, in F.

The two identities (part I's 'Zunits' and 'Zhalves', on P3, gating a2's reads only): each arbor unit as its own
compartment through the compartment path returns L0's saved base (E162's U0_megamat_P3) with 0 differing counts; two
compartments with every synapse halved between them (kcq.apl_units' equal2) return the family's saved run.

Parts (E190's CLI): --part amend-a2 (the amendment, from a clean worktree; commit it before any read it lists);
--part step0 --step0 a2 (step 0's tables, no simulation); --part identity --which Zunits Zhalves; --part plan lists a2's
first reads (in read_list_a2.csv, beside read_list.csv: a lane at an older commit never takes one; E190's `read_list`
gives both, a2's behind the others); --part advance and --part score take a2's cells and classes (piece B).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import sparse

from experiments import E190_glomerulus_apl_site_fits as M
from kcq import apl_units as AU
from kcq import harness as H

A2_ID = M.A2_ID
A2_KEY = f'{M.AMENDMENT_PREFIX}{A2_ID}'
A2_NOTE = 'notes/E190_amendment_a2_planner.md'
A2_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-18 16:13'
N_UNITS = 529
FRAME_EXPERIMENT = 'E160_coresponders'
FRAME_FILE = 'part_z_frames.json'
FRAME_CALYX = 'hemibrain'
TABLES_FILE = 'a2_unit_tables_hemibrain.npz'
TABLE_NAMES: Tuple[str, ...] = ('apl_kc', 'kc_apl', 'apl_pn', 'pn_apl')
LINEAGE_BAND: Tuple[float, float] = (0.2, 0.3)
RANDOM_SEED_BASE = 2026121800
# the partitions read with no gain: on the eight wirings (they carry fits) and on the hemibrain wiring and T
READ_ALL8: Tuple[str, ...] = ('ZQ4', 'ZR3', 'ZH2')
READ_FIVE: Tuple[str, ...] = ('ZC12', 'ZK64', 'ZH1', 'ZL4')
FIVE_WIRINGS: Tuple[str, ...] = ('real',) + M.T_WIRINGS
# K64 and L1 on the rest of S, for L0's fold points carried there
S_REST: Tuple[str, ...] = ('P1', 'P2', 'M1')
FOLD_CARRY: Tuple[str, ...] = ('L1', 'ZK64')
CARRY_INTO: Tuple[str, ...] = ('ZQ4', 'ZR3', 'ZH2')
# the compartment-gain cells (cell -> context), in a2's table's order; the joint cell in the quadrants (a1's local cell)
GAIN_CELLS: Dict[str, str] = {'zgH2': 'ZH2', 'zgR3': 'ZR3', 'zgQ4': 'ZQ4'}
JOINT_CONTEXT = 'ZQ4'
# a compartment site -> (the simulator's cell, the unit table whose rows carry it)
Z_SITE_CELL: Dict[str, Tuple[str, str]] = {'zaplbouton': ('wAPLPN_unscaled', 'apl_pn'),
                                          'zboutonapl': ('wPNAPL_unscaled', 'pn_apl'),
                                          'zaplclaw': ('wAPLKC_unscaled', 'apl_kc'),
                                          'zclawapl': ('wKCAPL_unscaled', 'kc_apl')}
Z_SITE_WORDS: Dict[str, str] = {'zaplbouton': 'APL->bouton by compartment', 'zboutonapl': 'bouton->APL by compartment',
                                'zaplclaw': 'APL->claw by compartment', 'zclawapl': 'claw->APL by compartment'}
ZMAP_WIRINGS: Tuple[str, ...] = M.MAP_WIRINGS
A2_FIRST_STEPS: Tuple[str, ...] = ('zbase', 'zlmap', 'zmap', 'zcarry', 'zfold')
# a listed read's columns the lock holds (E190's step 1's and a1's, with the fit and the point)
A2_LISTED_KEYS: Tuple[str, ...] = M.STEP1_KEYS + ('fit', 'point')
PARTITION_WORDS: Dict[str, str] = {
    'H2': "halves across the second axis: the units' median along the second axis",
    'Q4': "quadrants: each half of H2 at its own median along the third axis",
    'R3': "thirds from core to shell: the terciles of the units' radial index",
    'C12': 'cells: each quadrant at its own radial terciles',
    'K64': 'merged neighbours: each quadrant halved four more times, along the first, second, third and first axes',
    'H1': "halves along the long axis: the units' median along the first axis",
    'L4': "the lineages' parts: each unit to the lineage whose claws hold most of its shares",
}


def _a2_section_bounds(text: str) -> Tuple[int, int]:
    i = text.index('*Amendment a2')
    j = text.find('\n   - proposed by ', i)
    return i, (j if j > 0 else len(text))


def a2_section(path: Optional[Path] = None) -> str:
    """E190's entry from '*Amendment a2' to its proposal lines (the amendment's text as applied)."""
    t = M.entry_text(path)
    i, j = _a2_section_bounds(t)
    return t[i:j].rstrip() + '\n'


def lock_a2(lock: Mapping) -> dict:
    """The lock's amendment a2; RuntimeError until it is written."""
    am = lock.get(A2_KEY)
    if not am:
        raise RuntimeError('amendment a2 is not in the lock (--part amend-a2, then commit it)')
    return am


def has_a2(lock: Mapping) -> bool:
    return A2_KEY in lock


# ---------------------------------------------------------------------------
# the frame and the units' places

def frame_path() -> Path:
    """E160's part_z_frames.json in the shared directory (results/E160_coresponders/)."""
    return H.shared_dir() / 'results' / FRAME_EXPERIMENT / FRAME_FILE


def frame_record(path: Optional[Path] = None) -> dict:
    """The hemibrain's frame of record: centre, axes (rows, the long axis first) and scales, with the KCs' cuts, the
    file and its sha256."""
    p = Path(path) if path is not None else frame_path()
    fr = json.loads(p.read_text())[FRAME_CALYX]
    return dict(centre=[float(x) for x in fr['centre']], axes=[[float(x) for x in r] for r in fr['axes']],
                scales=[float(x) for x in fr['scales']], cuts=fr.get('cuts'), path=str(p),
                sha256=M._sha256_file(p))


def unit_ids() -> List[int]:
    """The arbor units in olfsysm's order (pyolfsysm's distances' index, the order of the unit tables' columns)."""
    from pyolfsysm.mb_model import load_apl_unit_distances
    return [int(u) for u in load_apl_unit_distances().index]


def unit_centroids() -> Tuple[pd.DataFrame, dict]:
    """The units' centroids (pyolfsysm's `load_apl_unit_centroids`, x y z in 8 nm voxels) in olfsysm's unit order, and
    a record of the synapse file."""
    from pyolfsysm import mb_model as PM
    c = PM.load_apl_unit_centroids()
    ids = unit_ids()
    if sorted(int(u) for u in c.index) != sorted(ids):
        raise RuntimeError("the centroids' units are not the distances' units")
    p = Path(PM.apl_synapses_path)
    return c.reindex(ids), dict(path=str(p), sha256=M._sha256_file(p), n_units=len(ids))


def unit_places(centroids: pd.DataFrame, frame: Mapping) -> pd.DataFrame:
    """Each unit's place in the frame (pure): x, y, z, the frame coordinates c1, c2, c3 (each axis in units of its SD,
    E160's `frame_coordinates`) and the radial index r."""
    P = centroids[['x', 'y', 'z']].to_numpy(dtype=float)
    C = ((P - np.asarray(frame['centre'])) @ np.asarray(frame['axes']).T) / np.asarray(frame['scales'])
    out = pd.DataFrame(dict(x=P[:, 0], y=P[:, 1], z=P[:, 2], c1=C[:, 0], c2=C[:, 1], c3=C[:, 2]),
                       index=pd.Index([int(u) for u in centroids.index], name='unit'))
    out['r'] = np.sqrt(np.sum(C ** 2, axis=1))
    return out


# ---------------------------------------------------------------------------
# the partitions (pure)

def rank_split(values: np.ndarray, ids: np.ndarray, k: int) -> np.ndarray:
    """Each element's part 0 .. k-1 of `values` cut by rank (ties by `ids`): the sorted elements split into k parts
    whose sizes differ by at most one (numpy's array_split: the first parts the larger)."""
    order = np.lexsort((np.asarray(ids), np.asarray(values, dtype=float)))
    out = np.empty(len(order), dtype=np.int64)
    for j, part in enumerate(np.array_split(order, int(k))):
        out[part] = j
    return out


def split_within(groups: np.ndarray, values: np.ndarray, ids: np.ndarray, k: int) -> np.ndarray:
    """Each group cut again by rank into k parts along `values`: group g's part j is g * k + j."""
    groups = np.asarray(groups, dtype=np.int64)
    out = np.empty(len(groups), dtype=np.int64)
    for g in np.unique(groups):
        sel = np.flatnonzero(groups == g)
        out[sel] = g * int(k) + rank_split(np.asarray(values)[sel], np.asarray(ids)[sel], k)
    return out


def geometric_partitions(places: pd.DataFrame) -> Dict[str, np.ndarray]:
    """The six cuts of the arbor's units by place (a2's table): H2, Q4, R3, C12, K64 and H1, each unit's compartment in
    the order of `places`."""
    ids = places.index.to_numpy()
    c1, c2, c3, r = (places[k].to_numpy(dtype=float) for k in ('c1', 'c2', 'c3', 'r'))
    one = np.zeros(len(ids), dtype=np.int64)
    h2 = split_within(one, c2, ids, 2)
    q4 = split_within(h2, c3, ids, 2)
    k64 = q4
    for v in (c1, c2, c3, c1):
        k64 = split_within(k64, v, ids, 2)
    return {'H2': h2, 'Q4': q4, 'R3': split_within(one, r, ids, 3), 'C12': split_within(q4, r, ids, 3), 'K64': k64,
            'H1': split_within(one, c1, ids, 2)}


def lineage_partition(claw_shares: sparse.spmatrix, claw_lineage: Sequence, places: pd.DataFrame,
                      lineages: Sequence[str]) -> Tuple[np.ndarray, dict]:
    """L4 (pure): each unit to the lineage whose claws hold most of its shares (`claw_shares` claws x units, the claws'
    APL->claw and claw->APL shares summed; a claw's lineage its KC's, None for a KC without one; a tie to the earlier
    lineage); a unit no claw holds a share of goes to the lineage of the nearest unit (by place in the frame) that one
    does. Returns (each unit's lineage index, a record with each lineage's part and whether each lies in
    LINEAGE_BAND)."""
    S = sparse.csr_matrix(claw_shares)
    lin = np.array([lineages.index(x) if x in lineages else -1 for x in claw_lineage], dtype=np.int64)
    tot = np.zeros((len(lineages), S.shape[1]))
    for i in range(len(lineages)):
        rows = np.flatnonzero(lin == i)
        if len(rows):
            tot[i] = np.asarray(S[rows].sum(axis=0)).ravel()
    lab = np.argmax(tot, axis=0).astype(np.int64)
    empty = tot.sum(axis=0) <= 0
    if empty.any():
        C = places[['c1', 'c2', 'c3']].to_numpy(dtype=float)
        held = np.flatnonzero(~empty)
        for u in np.flatnonzero(empty):
            d = np.sum((C[held] - C[u]) ** 2, axis=1)
            lab[u] = lab[held[int(np.argmin(d))]]
    n = len(lab)
    parts = {lineages[i]: float(np.mean(lab == i)) for i in range(len(lineages))}
    ok = all(LINEAGE_BAND[0] <= v <= LINEAGE_BAND[1] for v in parts.values())
    return lab, dict(parts=parts, counts={lineages[i]: int(np.sum(lab == i)) for i in range(len(lineages))},
                     n_units=n, n_without_claws=int(empty.sum()), band=list(LINEAGE_BAND), rule_holds=bool(ok),
                     n_claws_without_lineage=int(np.sum(lin < 0)))


def random_seed(k: int, draw: int) -> int:
    """A random partition's seed: RANDOM_SEED_BASE + 10 k + its draw (1 to 3)."""
    return RANDOM_SEED_BASE + 10 * int(k) + int(draw)


def random_partition(n_units: int, k: int, seed: int) -> np.ndarray:
    """The units dealt at random into k parts of equal size (sizes differ by at most one): numpy's
    default_rng(seed).permutation, split as `rank_split`."""
    order = np.random.default_rng(int(seed)).permutation(int(n_units))
    out = np.empty(int(n_units), dtype=np.int64)
    for j, part in enumerate(np.array_split(order, int(k))):
        out[part] = j
    return out


def random_contexts() -> Dict[str, Tuple[int, int]]:
    """The random partitions' contexts: 'ZD<n>r<i>' -> (n, draw)."""
    return {f'ZD{k}r{i}': (k, i) for k in M.Z_RANDOM_SIZES for i in range(1, M.Z_RANDOM_DRAWS + 1)}


def assignment_text(labels: np.ndarray) -> str:
    return ','.join(str(int(x)) for x in labels)


def assignment_sha(labels: np.ndarray) -> str:
    """sha256 of a partition: its units' compartments in olfsysm's unit order, as little-endian int64."""
    return hashlib.sha256(np.asarray(labels, dtype='<i8').tobytes()).hexdigest()


def sizes_of(labels: np.ndarray) -> List[int]:
    return np.bincount(np.asarray(labels, dtype=np.int64)).astype(int).tolist()


# ---------------------------------------------------------------------------
# the 529-unit tables and the merged tables

_TABLES: Dict[str, AU.UnitTables] = {}


def _tables_path() -> Path:
    return M.out_dir() / TABLES_FILE


def save_tables(t: AU.UnitTables, path: Path) -> None:
    out = {}
    for k in TABLE_NAMES:
        m = sparse.csr_matrix(getattr(t, k))
        out.update({f'{k}_data': m.data, f'{k}_indices': m.indices, f'{k}_indptr': m.indptr,
                    f'{k}_shape': np.asarray(m.shape)})
    tmp = path.with_name(f'.{path.name}.{M._host()}.{os.getpid()}.tmp.npz')
    np.savez(tmp, **out)
    os.replace(tmp, path)


def load_tables(path: Path, name: str = 'hemibrain') -> AU.UnitTables:
    z = np.load(path)
    m = {k: sparse.csr_matrix((z[f'{k}_data'], z[f'{k}_indices'], z[f'{k}_indptr']), shape=tuple(z[f'{k}_shape']))
         for k in TABLE_NAMES}
    return AU.UnitTables(name=name, **m)


def build_unit_tables() -> AU.UnitTables:
    """The hemibrain's 529-unit tables as olfsysm holds them: L0 built once on the hemibrain wiring at the family's
    start (E162's `build_units` at coupling 0, its `check_build`), `kcq.apl_units.tables_of`."""
    E162 = M._e162()
    p0, _ = M._e171().start_of(M.BASE, 'real', M.PANEL)
    built = E162.build_units('real', M.PANEL, dict(p0), 0.0, 'hemibrain')
    E162.check_build(built, 'hemibrain')
    _, rv, _ = built.vars()
    return AU.tables_of(rv)


def unit_tables() -> AU.UnitTables:
    """E162's hemibrain tables (sha256 E162's HEMIBRAIN_TABLES_SHA256, the same on every wiring), from
    results/.../a2_unit_tables_hemibrain.npz (written the first time by `build_unit_tables`), checked on load."""
    if 'hemibrain' in _TABLES:
        return _TABLES['hemibrain']
    want = M._e162().HEMIBRAIN_TABLES_SHA256
    p = _tables_path()
    M.fresh(M.out_dir())
    if p.exists():
        t = load_tables(p)
    else:
        t = build_unit_tables()
        if t.digest() == want:
            save_tables(t, p)
    if t.digest() != want:
        raise RuntimeError(f"the 529-unit tables have sha256 {t.digest()}, not E162's {want}")
    _TABLES['hemibrain'] = t
    return t


def indicator(labels: np.ndarray, n: Optional[int] = None) -> sparse.csr_matrix:
    """The units x compartments membership (one 1 a unit)."""
    lab = np.asarray(labels, dtype=np.int64)
    n = int(lab.max()) + 1 if n is None else int(n)
    return sparse.csr_matrix((np.ones(len(lab)), (np.arange(len(lab)), lab)), shape=(len(lab), n))


def merged_tables(tables: AU.UnitTables, labels: np.ndarray, name: str) -> AU.UnitTables:
    """The unit tables with the units merged by `labels` (pure): each claw's and bouton's shares summed over each
    compartment's units (each table times the membership), checked as olfsysm checks them."""
    if len(labels) != tables.n_units:
        raise ValueError(f'{len(labels)} labels for {tables.n_units} units')
    I = indicator(labels)
    out = {}
    for k in TABLE_NAMES:
        m = sparse.csr_matrix(sparse.csr_matrix(getattr(tables, k)) @ I)
        m.sum_duplicates()
        m.sort_indices()
        out[k] = m
    t = AU.UnitTables(name=name, **out)
    AU.check_tables(t)
    return t


# ---------------------------------------------------------------------------
# the contexts' partitions (from the lock)

def is_z(context: str) -> bool:
    return str(context) in M.Z_CONTEXTS


def context_record(context: str, lock: Mapping) -> dict:
    """A compartment context's record in the lock's amendment a2."""
    rec = (lock_a2(lock).get('contexts') or {}).get(context)
    if not rec:
        raise RuntimeError(f'{context}: not a context of amendment a2')
    return rec


def context_labels(context: str, lock: Mapping) -> np.ndarray:
    """A compartment context's partition from the lock (each unit's compartment in olfsysm's unit order), its sha256
    checked."""
    rec = context_record(context, lock)
    lab = np.array([int(x) for x in str(rec['assignment']).split(',')], dtype=np.int64)
    if assignment_sha(lab) != rec['sha256']:
        raise RuntimeError(f"{context}: the lock's partition does not match its sha256")
    return lab


_MERGED: Dict[Tuple[str, str], AU.UnitTables] = {}


def context_tables(context: str, lock: Optional[Mapping] = None) -> AU.UnitTables:
    """A compartment context's merged tables (`merged_tables` of E162's tables by the lock's partition), cached per
    process and lock."""
    lock = lock if lock is not None else M.require_lock(check_git=False)
    key = (context, str(lock.get('sha256')))
    if key not in _MERGED:
        _MERGED[key] = merged_tables(unit_tables(), context_labels(context, lock), name=context)
    return _MERGED[key]


# ---------------------------------------------------------------------------
# gains by compartment: the profile files and the factor

@dataclass(frozen=True)
class ZProfile:
    """Gains by compartment at one site: `partition` the compartment context whose compartments they are (e.g.
    'ZQ4'), `scores` the log-gains by compartment index."""
    partition: str
    scores: pd.Series


ZPROFILE_COLUMNS: Tuple[str, ...] = ('compartment', 'score', 'site', 'partition')


def zprofile_label(context: str, zsite: str, compartment: int, dose: float = M.MAP_DOSE) -> str:
    """'E190z-<context>-<zsite>-c<k>-x<dose>': a compartment-gain map read's label and profile name."""
    return M._name(f'E190z-{context}-{zsite}-c{int(compartment)}-x{M.mult_label(dose)}')


def write_zprofile(name: str, zsite: str, partition: str, scores: Mapping[int, float]) -> Tuple[Path, str]:
    """profiles/<name>.csv of gains by compartment (compartment, score, site, partition; the nonzero scores by
    compartment), as E190's `write_profile`: a file written before is kept when it holds the same scores and refused
    otherwise. Returns (path, sha256)."""
    if zsite not in Z_SITE_CELL or not is_z(partition):
        raise ValueError(f'{zsite=} {partition=}')
    rows = sorted((int(k), float(v)) for k, v in scores.items() if float(v) != 0.0)
    if not rows:
        raise ValueError(f'{name}: no nonzero gain')
    df = pd.DataFrame([dict(compartment=k, score=v, site=zsite, partition=partition) for k, v in rows],
                      columns=list(ZPROFILE_COLUMNS))
    p = M.profiles_dir() / f'{M._name(name)}.csv'
    text = df.to_csv(index=False)
    if p.exists():
        if p.read_text() != text:
            old = pd.read_csv(p, float_precision='round_trip')
            same = (list(old.columns) == list(ZPROFILE_COLUMNS) and len(old) == len(df)
                    and np.array_equal(old['compartment'].to_numpy(), df['compartment'].to_numpy())
                    and np.array_equal(old['score'].to_numpy(dtype=float), df['score'].to_numpy(dtype=float))
                    and list(old['site'].astype(str)) == list(df['site'])
                    and list(old['partition'].astype(str)) == list(df['partition']))
            if not same:
                raise RuntimeError(f'{p}: written before with other scores; remove it by hand if that is meant')
        return p, M._sha256_file(p)
    tmp = p.with_name(f'.{p.name}.{M._host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, p)
    return p, M._sha256_file(p)


def is_zprofile(path: Path) -> bool:
    """Whether a profile file is of gains by compartment (its header's first column 'compartment')."""
    with open(path) as f:
        return f.readline().split(',')[0].strip() == 'compartment'


def load_zprofile(name: str, zsite: str, sha256: Optional[str] = None, root: Optional[Path] = None) -> ZProfile:
    """A compartment profile file's gains at a site, its sha256 checked where given."""
    root = Path(root) if root is not None else M.profiles_dir()
    p = root / f'{name}.csv'
    if sha256 is not None and (not p.exists() or M._sha256_file(p) != str(sha256)):
        raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(sha256)[:8]}...)")
    df = pd.read_csv(p, float_precision='round_trip')
    if list(df.columns) != list(ZPROFILE_COLUMNS):
        raise ValueError(f'{p.name}: not a compartment profile')
    df = df[df['site'].astype(str) == zsite]
    parts = set(df['partition'].astype(str))
    if len(parts) != 1:
        raise ValueError(f'{p.name}: {len(parts)} partitions at {zsite}')
    sc = pd.Series(df['score'].to_numpy(dtype=float), index=pd.Index(df['compartment'].astype(int), name='compartment'))
    if not np.isfinite(sc.to_numpy()).all() or (np.abs(sc.to_numpy()) > M.S_MAX + 1e-12).any():
        raise ValueError(f'{p.name}: a gain is not finite or outside +-ln 4')
    return ZProfile(partition=parts.pop(), scores=sc)


def compartment_factor(shares: sparse.spmatrix, gains: np.ndarray) -> np.ndarray:
    """A site's factor by gains by compartment (pure): each row's (claw's or bouton's) log-factor the mean of the
    compartments' log-gains by its shares, the factor divided by its mean over the rows with shares; a row without
    shares keeps 1 (it carries no weight: kcq.apl_units' support); every gain 0 gives exactly 1."""
    S = sparse.csr_matrix(shares)
    g = np.asarray(gains, dtype=float).ravel()
    if g.size != S.shape[1]:
        raise ValueError(f'{g.size} gains for {S.shape[1]} compartments')
    f = np.ones(S.shape[0])
    if not np.any(g != 0.0):
        return f
    tot = np.asarray(S.sum(axis=1)).ravel()
    ok = tot > 0
    e = np.exp(np.asarray(S @ g).ravel()[ok] / tot[ok])
    f[ok] = e / e.mean()
    return f


def zone_weights(weights: Mapping[str, pd.Series], zprofiles: Mapping[str, ZProfile], tables_of
                 ) -> Tuple[Dict[str, pd.Series], List[dict]]:
    """The four unscaled weights with gains by compartment applied (`compartment_factor` on the site's cell, the
    shares of the profile's partition, `tables_of(partition)`); one compartment site a cell. Returns (weights, a record
    per site)."""
    out = {c: weights[c] for c in weights}
    rec = []
    for zsite in M.Z_SITES:
        if zsite not in zprofiles:
            continue
        zp = zprofiles[zsite]
        cell, tab = Z_SITE_CELL[zsite]
        T = tables_of(zp.partition)
        n = T.n_units
        if len(zp.scores) and (int(zp.scores.index.max()) >= n or int(zp.scores.index.min()) < 0):
            raise ValueError(f'{zsite}: a compartment outside 0 .. {n - 1} of {zp.partition}')
        g = np.zeros(n)
        g[zp.scores.index.to_numpy(dtype=np.int64)] = zp.scores.to_numpy(dtype=float)
        S = getattr(T, tab)
        if S.shape[0] != len(out[cell]):
            raise RuntimeError(f'{zsite}: {S.shape[0]} rows of shares, {len(out[cell])} weights')
        f = compartment_factor(S, g)
        out[cell] = out[cell] * f
        ok = np.asarray(S.sum(axis=1)).ravel() > 0
        x = f[ok] if ok.any() else f
        rec.append(dict(site=zsite, cell=cell, partition=zp.partition, gains=g.tolist(), factor_min=float(x.min()),
                        factor_max=float(x.max()), factor_q10=float(np.quantile(x, 0.1)),
                        factor_q90=float(np.quantile(x, 0.9)), n_rows_shared=int(ok.sum())))
    return out, rec


def zone_point_weights(context: str, wiring: str, glom: Mapping[str, pd.Series], zprofiles: Mapping[str, ZProfile],
                       lock: Optional[Mapping] = None):
    """E190's `point_weights` for a read with gains by compartment: in a compartment context the profiles' partition
    must be the context's; under one APL (F) any compartment context's (the read back). Gains by glomerulus and by
    compartment are not mixed in one read. Returns (weights, base weights, W, factor record)."""
    if glom:
        raise ValueError('gains by glomerulus and by compartment in one read')
    if not (is_z(context) or context == M.BASE):
        raise ValueError(f'{context}: gains by compartment are read in their compartment context or under one APL')
    for zs, zp in zprofiles.items():
        if is_z(context) and zp.partition != context:
            raise ValueError(f'{zs}: gains of {zp.partition} read in {context}')
    lock = lock if lock is not None else M.require_lock(check_git=False)
    bw, W = M._e183().base_weights(M.CONTEXT_BASE[context], wiring)
    w, parts = zone_weights({c: bw[c] for c in M._e183().CELLS}, zprofiles, lambda p: context_tables(p, lock))
    return w, bw, W, dict(parts=parts, cells=sorted({p['cell'] for p in parts}))


# ---------------------------------------------------------------------------
# a read in a compartment context

def hold_and_run_zone(context: str, wiring: str, weights: Mapping[str, pd.Series], W: pd.DataFrame, label: str,
                      tables: Optional[AU.UnitTables] = None, lock: Optional[Mapping] = None) -> dict:
    """A read in a compartment context (E190's local contexts' hold): the family's model with `weights` (E183's
    `build_with`), the context's merged tables set with a zero coupling (E185's `set_units`), the family's saved
    megamat run's two response counts held (E161's `hold_arm`), E162's APL-off check, both conditions run with every
    stage saved and the claws read with their own compartment's inhibition (`kcq.apl_units.UnitsClawReader`), which
    must give the hold's outputs exactly; the compartments' potentials beside (E162's `potentials_table`). `tables`
    in place of the context's (the identities)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E162, E171, E183, E185 = M._e161(), M._e162(), M._e171(), M._e183(), M._e185()
    t0 = time.time()
    with M._family_module() as F:
        rlock = R.require_lock()
        p0, start = E171.start_of(M.BASE, wiring, M.PANEL)
        orn = B.panel_input(M.PANEL)
        read_targets = F.read_targets(wiring, M.PANEL, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    if tables is None:
        tables = context_tables(context, lock)
    built = E183.build_with(M.BASE, wiring, p0, weights)
    build = E185.set_units(built, tables)
    build.update(context=context, partition_sha256=(context_record(context, lock)['sha256']
                                                    if lock is not None and has_a2(lock) and is_z(context) else None))
    reader = AU.UnitsClawReader()
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hold['on'][0].size} entries, the saved run {size}")
    off = E162.apl_off_check(hold, start)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(M.PANEL, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    pot = E162.potentials_table(list(AU.RECORDS), int(build['n_units']))
    AU.RECORDS.clear()
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=build,
                apl_off=off, potentials=pot, seconds=round(time.time() - t0, 1), peak_rss_gb=M._e187()._peak_rss_gb())


# ---------------------------------------------------------------------------
# the two identities (part I's 'Zunits' and 'Zhalves', on P3)

def identity_units() -> dict:
    """'Zunits': each arbor unit as its own compartment (the merged tables of the identity partition, which must be
    E162's tables byte for byte) through the compartment path with every score 0 on P3, against L0's saved base (E162's
    U0_megamat_P3; E187's `identity_record`: 0 differing counts and responses, the held parameters the saved read's)."""
    E183, E187 = M._e183(), M._e187()
    wiring = M.IDENTITY_WIRING
    saved = E187.saved_base_run('L0', wiring)
    if saved is None:
        raise FileNotFoundError(f'L0: no saved base read on {wiring}')
    t = unit_tables()
    own = merged_tables(t, np.arange(t.n_units), name='Zunits')
    same_tables = own.digest() == M._e162().HEMIBRAIN_TABLES_SHA256
    w, bw, W, _ = M.point_weights(M.BASE, wiring, M.zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = hold_and_run_zone('Zunits', wiring, w, W, 'E190 identity Zunits', tables=own)
    rec = dict(E187.identity_record(rr, saved, 'Zunits', E187.saved_potentials('L0', wiring)),
               weights_are_base=same, tables_sha256=own.digest(), tables_are_e162s=bool(same_tables),
               n_units=int(rr['build']['n_units']), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(rec['exact'] and same and same_tables)
    del rr
    return rec


def identity_halves() -> dict:
    """'Zhalves': two compartments with every synapse halved between them (kcq.apl_units' `equal_shares` with 2)
    through the compartment path with every score 0 on P3, against the family's saved megamat run (E189's
    `identity_b_record`: 0 differing counts and responses, both hold factors exactly 1, the weights the base's)."""
    E183 = M._e183()
    wiring = M.IDENTITY_WIRING
    w, bw, W, _ = M.point_weights(M.BASE, wiring, M.zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    t = AU.equal_shares(W.shape[0], W.shape[1], 2)
    rr = hold_and_run_zone('Zhalves', wiring, w, W, 'E190 identity Zhalves', tables=t)
    pot = rr['potentials'].to_numpy(dtype=float)
    rec = dict(M._e189().identity_b_record(rr, same), tables_sha256=t.digest(), n_units=int(rr['build']['n_units']),
               units_max_abs_diff=float(np.max(np.abs(pot[:, 0] - pot[:, 1]))) if pot.shape[1] == 2 else None,
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    return rec


def identity_state(lock: Mapping) -> str:
    """a2's two identities under the lock ('exact', 'failed', 'missing'); they gate a2's reads alone."""
    return M.identity_state(lock, M.A2_IDENTITIES)


# ---------------------------------------------------------------------------
# a2's first reads (no fit): the bases, the quadrants' columns, the compartment-gain maps, the points carried

def zbase_rows(contexts_read: Sequence[str]) -> List[dict]:
    """The bases with every score 0 ('<context>-base'): ZQ4, ZR3 and ZH2 on the eight wirings, ZC12, ZK64, ZH1 and ZL4
    on the hemibrain wiring and T (those of `contexts_read`), L1 on P1, P2 and M1 (E162's U1 is saved on the rest)."""
    rows = []
    for ctx in READ_ALL8:
        if ctx in contexts_read:
            rows += [M._row('zbase', ctx, 'base', w, {}, kind='base') for w in M.ALL_WIRINGS]
    for ctx in READ_FIVE:
        if ctx in contexts_read:
            rows += [M._row('zbase', ctx, 'base', w, {}, kind='base') for w in FIVE_WIRINGS]
    rows += [M._row('zbase', 'L1', 'base', w, {}, kind='base') for w in S_REST]
    return rows


def k64_rest_rows() -> List[dict]:
    """ZK64's bases on P1, P2 and M1 (for L0's fold points carried there)."""
    return [M._row('zbase', 'ZK64', 'base', w, {}, kind='base') for w in S_REST]


def zlmap_rows(free: Optional[Sequence[str]] = None) -> List[dict]:
    """The quadrants' per-glomerulus columns: every free glomerulus at x2 at the five sites in ZQ4 on the hemibrain
    wiring (a1's local columns' form; 180 reads), the files the maps'."""
    rows = []
    for site in M.SITES:
        rows += [dict(r, kind='lmap', cell='joint') for r in
                 M.map_rows(site, free, JOINT_CONTEXT, (M.LOCAL_MAP_WIRING,), 'zlmap')]
    return rows


def zmap_rows(context: str, n_compartments: int) -> List[dict]:
    """A compartment-gain cell's map: each compartment at x2 (log-gain ln 2) at each of the four sites in its
    partition's context, on the hemibrain wiring and M1 (8 reads a compartment)."""
    cell = next(c for c, x in GAIN_CELLS.items() if x == context)
    rows = []
    for zsite in M.Z_SITES:
        for k in range(int(n_compartments)):
            name = zprofile_label(context, zsite, k)
            _, sha = write_zprofile(name, zsite, context, {k: float(np.log(M.MAP_DOSE))})
            for w in ZMAP_WIRINGS:
                rows.append(M._row('zmap', context, name, w, {zsite: (name, sha)}, site=zsite, point=f'c{k}', cell=cell,
                                   kind='zmap'))
    return rows


def _listed_profiles(rl: pd.DataFrame, label: str) -> Dict[str, Tuple[str, str]]:
    hit = rl[rl['label'] == label]
    if not len(hit):
        raise RuntimeError(f'{label} is not listed')
    return {s: tuple(v) for s, v in json.loads(hit.iloc[0]['profiles'] or '{}').items()}


def carried_points(fits: Mapping) -> Dict[str, str]:
    """The fitted points carried into the compartments: one APL's joint point of record and L0's ('joint',
    'L0-joint')."""
    out = {}
    for fid in ('joint', 'L0-joint'):
        f = (fits.get('fits') or {}).get(fid)
        rec = M.fit_points(f).get('record') if f and f.get('status') == 'ended' else None
        if not rec:
            raise RuntimeError(f"{fid}: no point of record (the fit has not ended)")
        out[fid] = rec['label']
    return out


def fold_points(fits: Mapping, rl: pd.DataFrame) -> Dict[str, str]:
    """L0's joint cell's four fold points and its first accepted step, by name ('fold0' .. 'fold3', 'step1')."""
    f = (fits.get('fits') or {}).get('L0-joint')
    if not f or not f.get('steps') or not f['steps'][0].get('accepted'):
        raise RuntimeError("L0's joint cell has no accepted first step")
    sel = rl[(rl['step'] == 'fold') & (rl['fit'] == 'L0-joint')]
    labs = {str(p): str(l) for p, l in sel.groupby('point')['label'].first().items()}
    if sorted(labs) != [f'fold{i}' for i in range(M.N_FOLDS)]:
        raise RuntimeError(f"L0's joint cell's folds are not all listed: {sorted(labs)}")
    labs['step1'] = str(f['steps'][0]['accepted'])
    return labs


def carried_rows(points: Mapping[str, str], rl: pd.DataFrame, contexts: Sequence[str]) -> List[dict]:
    """The fitted points of `points` read on T against half b in each of `contexts` (their own profile files)."""
    rows = []
    for ctx in contexts:
        for fid, lab in points.items():
            prof = _listed_profiles(rl, lab)
            rows += [M._row('zcarry', ctx, lab, w, prof, half='held', fit=fid, point='record', cell='joint')
                     for w in M.T_WIRINGS]
    return rows


def fold_carry_rows(points: Mapping[str, str], rl: pd.DataFrame, context: str) -> List[dict]:
    """L0's fold points and first accepted step read again on S against half a in `context` (20 reads)."""
    rows = []
    for name, lab in points.items():
        prof = _listed_profiles(rl, lab)
        rows += [M._row('zfold', context, lab, w, prof, half='fit', fit='L0-joint', point=name, cell='joint')
                 for w in M.S_WIRINGS]
    return rows


def first_rows(contexts: Mapping[str, Mapping], fits: Mapping, rl: pd.DataFrame,
               free: Optional[Sequence[str]] = None) -> List[dict]:
    """a2's first listing, in the order lanes take it forward (its tail the first dropped if lanes run short: L0's fold
    points in ZK64 with its three bases, then the thirds' compartment-gain map, then the points carried into ZR3 and
    ZH2): the bases; the quadrants' columns; the quadrants' and the halves' compartment-gain maps; L0's fold points in
    L1; the points carried into ZQ4; those carried into ZR3 and ZH2; the thirds' compartment-gain map; ZK64's three
    bases and L0's fold points there."""
    read = [c for c, r in contexts.items() if r.get('read')]
    pts = carried_points(fits)
    fpts = fold_points(fits, rl)
    rows = zbase_rows(read)
    rows += zlmap_rows(free)
    rows += zmap_rows('ZQ4', contexts['ZQ4']['n']) + zmap_rows('ZH2', contexts['ZH2']['n'])
    rows += fold_carry_rows(fpts, rl, 'L1')
    rows += carried_rows(pts, rl, ('ZQ4',))
    rows += carried_rows(pts, rl, ('ZR3', 'ZH2'))
    rows += zmap_rows('ZR3', contexts['ZR3']['n'])
    if 'ZK64' in read:
        rows += k64_rest_rows() + fold_carry_rows(fpts, rl, 'ZK64')
    return rows


# ---------------------------------------------------------------------------
# the amendment

A2_STATEMENTS: Tuple[str, ...] = (
    "a2's reads are kept in read_list_a2.csv beside read_list.csv, so that a lane at an older commit (which cannot read "
    "a compartment context) never takes one; E190's read_list gives both, a2's rows with wave 'a2', and a lane takes "
    "them only when no other listed read is open to it (behind the others, forward or from the far end).",
    "Every read of wave a2 waits on a2's two identities ('Zunits', 'Zhalves') under the lock or one it was amended "
    "from; a failed one is outcome (y) and stops a2's reads alone; the entry's and a1's reads go on.",
    "The 529-unit tables are E162's (sha256 c9a20cfb...), built once (L0 on the hemibrain wiring, E162's build_units "
    "and check_build) and kept in results/.../a2_unit_tables_hemibrain.npz, checked against that sha256 on every load.",
    "A compartment's shares are its units' summed (`merged_tables`); a compartment context is E183's build_with of the "
    "family's weights with E185's set_units of the merged tables (zero coupling) and kcq.apl_units' UnitsClawReader.",
    "A partition's parts by rank: the units sorted by the coordinate, ties by unit ID, split into k parts whose sizes "
    "differ by at most one (the first parts the larger); the compartments numbered lo before hi along each cut (Q4 "
    "2 x H2 + the third axis's half; C12 3 x Q4 + the radial third; K64 16 x Q4 + the four halvings in their order).",
    "L4: a claw's shares are its APL->claw and claw->APL shares summed, its lineage its KC's (kcq.kc_lineages); a unit "
    "no claw holds a share of goes to the lineage of the nearest unit in the frame that one does.",
    "A compartment gain's factor: each row's log-factor the share-weighted mean of the compartments' log-gains, divided "
    "by the mean of the factor over the rows with shares (a row without shares carries no weight and keeps 1).",
    "The bases of the five-wiring partitions are read on the hemibrain wiring and T; ZK64's and L1's on P1, P2 and M1 "
    "too, for L0's fold points carried there; L1's base on the hemibrain wiring and T is E162's saved U1.",
    "The points carried into ZQ4, ZR3 and ZH2 are the fits' points of record ('joint' and 'L0-joint', fits.json's "
    "lowest simulated loss) with their own profile files; L0's fold points are its four folds and its first accepted "
    "step (fits.json).",
    "A compartment-gain map's column is the change of the entries per unit log-gain from the context's base, the mean "
    "of the two wirings; its free candidate the minimum-norm least squares within each site's zero-sum space (a "
    "site's columns sum to about zero by design).",
)


def a2_amendment(lock: Optional[Mapping] = None, log=print) -> dict:
    """Amendment a2 (atlas 2026-12-18 16:34; planned by A2_PLANNER): its text and the planner's note (sha256), the
    frame, the units' centroids and the tables (sha256), every compartment context (its partition, sizes and sha256;
    L4's rule; the random partitions' seeds), the sites of a compartment gain, the identities, the first reads it lists
    (bases, the quadrants' columns, the compartment-gain maps, the points carried), the wave's budget and the cap."""
    from experiments import E83_cross_wiring_fit as E83
    from kcq import kc_lineages as KL
    lock = lock if lock is not None else M.require_lock()
    sec = a2_section()
    note = H.shared_dir() / A2_NOTE
    fr = frame_record()
    cent, crec = unit_centroids()
    places = unit_places(cent, fr)
    t = unit_tables()
    geo = geometric_partitions(places)
    W = E83.wiring_parts('real')['W']
    if W.shape != (t.apl_kc.shape[0], t.apl_pn.shape[0]):
        raise RuntimeError(f"the hemibrain wiring's {W.shape} is not the tables' claws and boutons")
    lt = KL.load_kc_lineages()
    claw_lin = KL.kc_lineage(W.index.get_level_values(H.KC_ID_LEVEL), lt).to_numpy()
    l4, l4rec = lineage_partition(t.apl_kc + t.kc_apl, claw_lin, places, list(KL.LINEAGES))
    geo['L4'] = l4
    contexts = {}
    for p in M.Z_PARTITIONS:
        lab = geo[p]
        ctx = f'Z{p}'
        read = bool(l4rec['rule_holds']) if p == 'L4' else True
        contexts[ctx] = dict(partition=p, kind='lineage' if p == 'L4' else 'place', words=PARTITION_WORDS[p],
                             n=int(lab.max()) + 1, sizes=sizes_of(lab), assignment=assignment_text(lab),
                             sha256=assignment_sha(lab), read=read,
                             reads_on=(list(M.ALL_WIRINGS) if ctx in READ_ALL8 else list(FIVE_WIRINGS)) if read else [])
    for ctx, (k, i) in random_contexts().items():
        seed = random_seed(k, i)
        lab = random_partition(t.n_units, k, seed)
        contexts[ctx] = dict(partition=f'D{k}', kind='random', words=f'the units dealt at random into {k} equal parts, '
                             f'draw {i}', n=k, draw=i, seed=seed, sizes=sizes_of(lab), assignment=assignment_text(lab),
                             sha256=assignment_sha(lab), read=False, reads_on=[])
    fits = M.load_fits()
    rl = M.read_list()
    rows = first_rows(contexts, fits, rl)
    check_first_rows(rows)
    log(f"E190 a2: L4's parts {l4rec['parts']} (rule {'holds' if l4rec['rule_holds'] else 'fails'}); "
        f'{len(rows)} first reads')
    return dict(
        id=A2_ID, words=("APL as the calyx's compartments: read with no gain, with the joint per-glomerulus fit made "
                         "again inside the quadrants and with one gain per compartment; the odor folds read for every "
                         "fit and carried to coupled and to merged units"),
        text=dict(source=M.PRIORITIES, text=sec, sha256=M._sha_text(sec)),
        planner=A2_PLANNER, planner_note=dict(path=A2_NOTE, sha256=M._sha256_file(note) if note.exists() else None),
        frame=fr, centroids=crec, unit_ids=assignment_text(np.asarray(unit_ids())),
        tables=dict(sha256=t.digest(), file=TABLES_FILE, e162=M._e162().HEMIBRAIN_TABLES_SHA256),
        lineages=dict(path=lt.attrs.get('path'), sha256=lt.attrs.get('sha256'), l4=l4rec),
        contexts=contexts, z_sites={z: dict(cell=c, table=tab, words=Z_SITE_WORDS[z]) for z, (c, tab) in
                                     Z_SITE_CELL.items()},
        gain_cells={c: dict(context=x, n=contexts[x]['n'], gains=4 * contexts[x]['n'],
                            in_effect=4 * (contexts[x]['n'] - 1), map_reads=8 * contexts[x]['n'])
                    for c, x in GAIN_CELLS.items()},
        joint_cell=dict(cell='joint', context=JOINT_CONTEXT, columns=len(M.SITES) * len(M.free_glomeruli()),
                        wiring=M.LOCAL_MAP_WIRING),
        carried=dict(points=carried_points(fits), contexts=list(CARRY_INTO), wirings=list(M.T_WIRINGS)),
        fold_carried=dict(points=fold_points(fits, rl), contexts=list(FOLD_CARRY), wirings=list(M.S_WIRINGS)),
        identities=dict(wiring=M.IDENTITY_WIRING, which=list(M.A2_IDENTITIES),
                        Zunits=dict(against="L0's saved base (E162's U0_megamat_P3)",
                                    rule="E187's identity_record, the merged tables E162's byte for byte"),
                        Zhalves=dict(against="the family's saved megamat run on P3",
                                     rule="E189's identity_b_record (0 differing counts, both factors 1)"),
                        gates="a2's reads only"),
        reads=dict(listed=[{k: r.get(k, '') for k in A2_LISTED_KEYS} for r in rows],
                   n=len(rows), by_step={s: sum(r['step'] == s for r in rows) for s in A2_FIRST_STEPS},
                   file=M.READ_LIST_A2),
        wave=dict(id=M.A2_WAVE, budget=M.A2_BUDGET, steps=list(M.A2_STEPS)), read_cap=M.A2_CAP,
        statements=list(A2_STATEMENTS), time=M._now(), host=M._host())


def write_a2_amendment() -> dict:
    """Writes amendment a2 over the committed lock (refused once written, or before a1's)."""
    lock = M.require_lock()
    if has_a2(lock):
        raise RuntimeError('amendment a2 is in the lock already')
    if f'{M.AMENDMENT_PREFIX}{M.A1_ID}' not in lock:
        raise RuntimeError('amendment a2 follows a1')
    return M.write_amendment(a2_amendment(lock))


# ---------------------------------------------------------------------------
# checks of a2's listed reads

def check_first_rows(rows: Sequence[Mapping]) -> None:
    """RuntimeError unless every first read follows its rule: a base has no profile; a quadrants' column is its site's
    map file at its glomerulus in ZQ4 on the hemibrain wiring; a compartment-gain map read is its compartment's file
    in its context on the hemibrain wiring or M1; a carried point is read in a compartment context or L1."""
    for r in rows:
        prof = json.loads(r['profiles'] or '{}')
        st, ctx = r['step'], r['context']
        if st == 'zbase':
            ok = not prof and (is_z(ctx) or ctx == 'L1') and r['label'] == 'base'
        elif st == 'zlmap':
            ok = (ctx == JOINT_CONTEXT and r['wiring'] == M.LOCAL_MAP_WIRING and list(prof) == [r['site']]
                  and prof[r['site']][0] == M.map_label(r['site'], r['glomerulus']))
        elif st == 'zmap':
            ok = (ctx in GAIN_CELLS.values() and r['wiring'] in ZMAP_WIRINGS and list(prof) == [r['site']]
                  and re.fullmatch(r'c\d+', str(r.get('point', ''))) is not None
                  and prof[r['site']][0] == zprofile_label(ctx, r['site'], int(str(r['point'])[1:])))
        elif st in ('zcarry', 'zfold'):
            ok = bool(prof) and (is_z(ctx) or ctx == 'L1') and all(s in M.SITES for s in prof)
        else:
            ok = False
        if not ok:
            raise RuntimeError(f"{r['tag']}: not an a2 first read by its rule")


def check_rows(rows: Sequence[Mapping], lock: Mapping) -> None:
    """RuntimeError unless every listed a2 read of the first listing is the lock's (its tag and profiles), and the
    others are a2's steps in an a2 context (piece B's rules in `check_later_row`)."""
    fixed = {r['tag']: r['profiles'] for r in (lock_a2(lock).get('reads') or {}).get('listed') or []}
    for r in rows:
        if r['step'] in A2_FIRST_STEPS:
            if r['tag'] not in fixed or json.loads(r['profiles'] or '{}') != json.loads(fixed[r['tag']] or '{}'):
                raise RuntimeError(f"{r['tag']}: an a2 first read that is not the lock's")
        elif r['step'] not in M.A2_STEPS:
            raise RuntimeError(f"{r['tag']}: step {r['step']} is not a2's")


def plan_rows(lock: Mapping) -> List[dict]:
    """a2's first reads as the lock holds them, each profile file's sha256 checked against the lock's."""
    rows = [dict(r) for r in (lock_a2(lock).get('reads') or {}).get('listed') or []]
    seen: Dict[str, Optional[str]] = {}
    for r in rows:
        for _, (nm, sha) in json.loads(r['profiles'] or '{}').items():
            if nm not in seen:
                p = M.profiles_dir() / f'{nm}.csv'
                seen[nm] = M._sha256_file(p) if p.exists() else None
            if seen[nm] != sha:
                raise RuntimeError(f"profiles/{nm}.csv is not the lock's (sha256 {sha[:8]}...)")
    check_first_rows(rows)
    return rows


# ---------------------------------------------------------------------------
# step 0 (no simulation): the partitions' tables of record

def _bouton_shares(t: AU.UnitTables) -> sparse.csr_matrix:
    """Each bouton's shares of the units over both directions (APL->bouton and bouton->APL summed and normalized; rows
    without synapses 0)."""
    S = sparse.csr_matrix(t.apl_pn + t.pn_apl)
    tot = np.asarray(S.sum(axis=1)).ravel()
    inv = np.where(tot > 0, 1.0 / np.where(tot > 0, tot, 1.0), 0.0)
    return sparse.csr_matrix(sparse.diags(inv) @ S)


def _claw_shares(t: AU.UnitTables) -> sparse.csr_matrix:
    S = sparse.csr_matrix(t.apl_kc + t.kc_apl)
    tot = np.asarray(S.sum(axis=1)).ravel()
    inv = np.where(tot > 0, 1.0 / np.where(tot > 0, tot, 1.0), 0.0)
    return sparse.csr_matrix(sparse.diags(inv) @ S)


def group_largest_share(shares: np.ndarray, groups: np.ndarray, min_size: int = 1) -> pd.DataFrame:
    """Per group (rows with shares only), the mean of its rows' shares over the compartments and the largest of them
    (pure): rows x compartments `shares`; groups with fewer than `min_size` rows left out."""
    X = np.asarray(shares, dtype=float)
    ok = X.sum(axis=1) > 0
    df = pd.DataFrame(X[ok])
    df['group'] = np.asarray(groups)[ok]
    g = df.groupby('group')
    m = g.mean()
    n = g.size()
    m = m[n >= min_size]
    out = pd.DataFrame({'n': n[n >= min_size], 'largest': m.max(axis=1), 'largest_compartment': m.idxmax(axis=1)})
    for c in m.columns:
        out[f'share_c{int(c)}'] = m[c]
    return out


def dealt_largest(shares: np.ndarray, groups: np.ndarray, min_size: int, n_draws: int = 200, seed: int = 0) -> float:
    """The mean over groups of the largest compartment's share with the rows dealt at random among the groups (group
    sizes kept), averaged over `n_draws`."""
    rng = np.random.default_rng(seed)
    X = np.asarray(shares, dtype=float)
    ok = X.sum(axis=1) > 0
    Xg, gg = X[ok], np.asarray(groups)[ok]
    vals = []
    for _ in range(int(n_draws)):
        vals.append(float(group_largest_share(Xg, rng.permutation(gg), min_size)['largest'].mean()))
    return float(np.mean(vals))


def cramers_v(a: Sequence, b: Sequence) -> float:
    """Cramér's V of two labelings (pure)."""
    tab = pd.crosstab(pd.Series(list(a)), pd.Series(list(b))).to_numpy(dtype=float)
    n = tab.sum()
    if n == 0 or min(tab.shape) < 2:
        return float('nan')
    e = tab.sum(axis=1, keepdims=True) * tab.sum(axis=0, keepdims=True) / n
    chi2 = float(np.sum((tab - e) ** 2 / np.where(e > 0, e, 1.0)))
    return float(np.sqrt(chi2 / (n * (min(tab.shape) - 1))))


PLANNER_LOOK: Dict[str, Tuple[float, float]] = {'H2': (0.86, 0.69), 'Q4': (0.66, 0.51), 'R3': (0.65, 0.57),
                                                'C12': (0.44, 0.32), 'K64': (0.24, 0.20), 'H1': (0.62, 0.65)}


def part_step0_a2(lock: Optional[Mapping] = None, log=print, n_draws: int = 200) -> dict:
    """a2's step 0 (no simulation): for each partition, its compartments' sizes and a glomerulus's largest
    compartment's share of its boutons (the mean over the glomeruli with four or more boutons, from the boutons' synapse
    shares, against the boutons dealt at random among the glomeruli), each glomerulus's shares by compartment
    (step0_a2_glomeruli_<partition>.csv); a KC's largest quadrant's share of its claws against the claws dealt at
    random among the KCs; the eight glomeruli with the largest map columns at APL->bouton and their largest quadrant's
    share; the arbor's units by E160's zones cut on the KCs (radial thirds, sectors); L4's parts and Cramér's V of the
    units' lineage with H1. Writes step0_a2.json and step0_a2_partitions.csv, with the planner's look beside."""
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E160_calyx_zones as E160
    from kcq import kc_lineages as KL
    lock = lock if lock is not None else M.require_lock(check_git=False)
    a2 = lock_a2(lock)
    t = unit_tables()
    W = E83.wiring_parts('real')['W']
    glom = np.asarray(W.columns.get_level_values('glomerulus')).astype(str)
    kc = np.asarray(W.index.get_level_values(H.KC_ID_LEVEL))
    B = _bouton_shares(t)
    C = _claw_shares(t)
    rows, out = [], dict(lock_sha256=lock['sha256'], time=M._now(), host=M._host(), **M._commits())
    for p in M.Z_PARTITIONS:
        ctx = f'Z{p}'
        lab = context_labels(ctx, lock)
        I = indicator(lab)
        Bp = np.asarray((B @ I).todense())
        g = group_largest_share(Bp, glom, 4)
        dealt = dealt_largest(Bp, glom, 4, n_draws)
        M._write_csv(g.reset_index().rename(columns={'group': 'glomerulus'}), f'step0_a2_glomeruli_{p}.csv')
        look = PLANNER_LOOK.get(p)
        rows.append(dict(partition=p, context=ctx, n=int(lab.max()) + 1, size_min=int(min(sizes_of(lab))),
                         size_max=int(max(sizes_of(lab))), sha256=a2['contexts'][ctx]['sha256'],
                         read=a2['contexts'][ctx]['read'], n_glomeruli=int(len(g)),
                         glomerulus_largest=float(g['largest'].mean()), dealt_largest=dealt,
                         planner_largest=look[0] if look else None, planner_dealt=look[1] if look else None))
        log(f"E190 a2 step 0 {p}: sizes {min(sizes_of(lab))}-{max(sizes_of(lab))}, a glomerulus's largest compartment "
            f"{rows[-1]['glomerulus_largest']:.3f} (dealt {dealt:.3f}; planner {look})")
    out['partitions'] = rows
    M._write_csv(pd.DataFrame(rows), 'step0_a2_partitions.csv')
    lq = context_labels('ZQ4', lock)
    Cq = np.asarray((C @ indicator(lq)).todense())
    kcs = group_largest_share(Cq, kc, 2)
    out['kc_largest_quadrant'] = dict(mean=float(kcs['largest'].mean()), dealt=dealt_largest(Cq, kc, 2, n_draws),
                                      n_kcs=int(len(kcs)), planner=(0.58, 0.49),
                                      words="the mean over KCs with two or more claws with shares of the largest "
                                            "quadrant's share of their claws, against claws dealt at random among KCs")
    probes = (M._read_json(M.out_dir() / 'probes.json').get('sites') or {}).get(M.E184_SITE) or {}
    top = list(probes.get('glomeruli') or [])
    if not top:
        try:
            top = M.probe_glomeruli(M.site_map(M.E184_SITE)[0])
        except Exception as e:          # recorded; a description
            out['top_aplbouton_error'] = f'{type(e).__name__}: {e}'[:300]
    gq = group_largest_share(np.asarray((B @ indicator(lq)).todense()), glom, 1)
    out['top_aplbouton'] = dict(glomeruli=top, largest_quadrant={x: float(gq.loc[x, 'largest']) for x in top
                                                                 if x in gq.index},
                                n_under_0p6=int(sum(float(gq.loc[x, 'largest']) < 0.6 for x in top if x in gq.index)),
                                planner='six of eight under 0.6')
    fr = a2['frame']
    places = unit_places(unit_centroids()[0], fr)
    z = E160.zones(places[['x', 'y', 'z']].to_numpy(dtype=float),
                   E160.Frame('hemibrain', np.asarray(fr['centre']), np.asarray(fr['axes']), np.asarray(fr['scales'])),
                   cuts=fr['cuts'])
    out['units_by_kc_zones'] = dict(radial={k: float(v) for k, v in z['zone_radial'].value_counts(normalize=True).items()},
                                    sector={k: float(v) for k, v in z['zone_sector'].value_counts(normalize=True).items()},
                                    planner=dict(radial=(0.10, 0.12, 0.78), sector='0.18 to 0.32'))
    l4 = context_labels('ZL4', lock)
    h1 = context_labels('ZH1', lock)
    out['l4'] = dict(a2['lineages']['l4'], cramers_v_h1=cramers_v(l4, h1), planner_cramers_v=0.93,
                     lineages=list(KL.LINEAGES))
    out['bouton_position'] = 'E160 part Z of record (part_z_positions.csv), not recomputed here'
    M._write_json(M.out_dir() / 'step0_a2.json', out)
    log(f"E190 a2 step 0: KC's largest quadrant {out['kc_largest_quadrant']['mean']:.3f} (dealt "
        f"{out['kc_largest_quadrant']['dealt']:.3f}); top APL->bouton glomeruli under 0.6 in one quadrant: "
        f"{out['top_aplbouton']['n_under_0p6']} of {len(top)}; units by the KCs' radial thirds "
        f"{out['units_by_kc_zones']['radial']}; L4 Cramér's V with H1 {out['l4']['cramers_v_h1']:.3f}")
    return out

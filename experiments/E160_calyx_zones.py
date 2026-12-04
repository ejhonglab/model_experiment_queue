#!/usr/bin/env python3
"""E160's part Z, the calyx's zones (experiment_priorities.md, E160, design item 5; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-03 11:37; atlas's part, claimed 2026-12-03 12:03, stub by atlas's session,
claude-opus-5-5; released to hal 2026-12-04 and implemented by hal's code subagent, claude-opus-5-5, to the lock's
zone definitions and the rulings of 2026-12-03 13:28).

What it reads: Pratyush's connectome tables only (the hemibrain's of 2025-12-05 in olfsysm's
pyolfsysm/data/from_pratyush/2025-12-05/, and the male CNS's of 2026-10-25 in the shared directory's
data/Male-CNS_Tom/, both calyces), the PN->KC synapses as E97 reads them (`E97.pn_claw_synapses`, the loader's file on
the hemibrain). No model is read.

The zones (the lock's "zones", fixed by disco's lock of 2026-12-03 13:08): a frame of each calyx's own, the principal
axes of its PN->KC synapses, each scaled by the synapses' SD along it; the core, middle and shell thirds of a radial
index, cut at the calyx's KCs' terciles; the halves along each axis, cut at the KCs' median (a KC at the median goes to
lo); four 90 degree sectors about the long axis; in the male CNS the tables' own calyx modules as well. A claw's place
is the centroid of its synapses, a KC's the centroid of its PN->KC synapses in the calyx, a bouton's the centroid of its
presynapses (atlas's proposal of 2026-12-03 12:02, in the lock). The calyx's synapses are E97's (ruling 11: "no ROI rule
on the male CNS, as E97 read it"): on the hemibrain both ends in the official calyx ROI CA(R) (the loader's rule), on
the male CNS every synapse of the KC's side. The male CNS's module (ruling 11, notes/E160_rulings.md, and
notes/E160_rulings_edits.md): `zone_module` is the r0.1_s0 module with the largest sum of n_synapses over the KC's
claws (ties: among the tied modules the one holding the KC's largest claw, then the lower label), its share saved as
`module_share`; k0.1_s0 and r0.1_s1 to s4 go beside in columns named `module_*`, never `zone_*` (disco's `kc_classes`
takes every `zone_` column as a zone family).

The tables (part Z):
- how much of a bouton's position its glomerulus gives: per axis of the frame, the share of the variance of the
  boutons' positions that the glomerulus label explains (one-way, the between-glomeruli sum of squares over the
  total), against the labels permuted among boutons (`glomerulus_position_share`);
- how near a KC's claws lie to one another: the mean distance of a KC's claws from its own centroid, against claws
  permuted among KCs (`claw_spread`);
- the KC types by zone (`types_by_zone`).
The model's co-responders by zone (part W's zone class and the entry's (g)) are disco's reading, not part Z's:
`coresponders_by_zone` is not implemented here.

Outputs (results/E160_coresponders/, disco's folder, written by `score_part_z`): zones_<calyx>.parquet (one row per KC:
kc_id, the body ID of its calyx's table, and its zone labels, with its place, frame coordinates and radial index
beside; disco's form of 2026-12-03 12:06, for parts W and O), part_z_frames.json, part_z_positions.csv,
part_z_claw_spread.csv, part_z_types_by_zone.csv, part_z_zone_counts.csv, provenance_part_z.json; every table has a
`key` column of plain ASCII row names. Positions are in the tables' 8 nm voxels.

Usage (from the repository root, with -m; requires E160's committed lock and rulings' record):
    ./venv/bin/python -u -m experiments.E160_calyx_zones --part z
"""
from __future__ import annotations

import argparse
import hashlib
import json
import socket
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

EXPERIMENT = 'E160_coresponders'
PART = 'part_z'
SCRIPT = 'experiments/E160_calyx_zones.py'
CALYCES: Tuple[str, ...] = ('hemibrain', 'malecns_left', 'malecns_right')
# each calyx's brain (E97's names) and KC side
CALYX_OF: Dict[str, Tuple[str, str]] = {'hemibrain': ('hemibrain', 'R'), 'malecns_left': ('malecns', 'L'),
                                         'malecns_right': ('malecns', 'R')}
SIDE_NAME: Dict[str, str] = {'L': 'Left', 'R': 'Right'}
MALECNS_STAMP = '2026-10-25-17-31-06'
HEMIBRAIN_PN_SYN_FILE = 'PN_Synapse_Assignments_Hemibrain_2025-12-05-13-39-22.parquet'
N_PERMUTATIONS = 200
PERMUTATION_SEED = 0
RADIAL_THIRDS: Tuple[str, ...] = ('core', 'middle', 'shell')
HALF_LABELS: Tuple[str, str] = ('lo', 'hi')
N_SECTORS = 4
SECTOR_LABELS: Tuple[str, ...] = ('a2_pos', 'a3_pos', 'a2_neg', 'a3_neg')
ZONE_COLUMNS: Tuple[str, ...] = ('zone_radial', 'zone_half1', 'zone_half2', 'zone_half3', 'zone_sector')
VOXEL_UM = 0.008                 # the tables' 8 nm voxels (data/Male-CNS_Tom/README.md, inferred from their range)
DIRS: Dict[str, Path] = {}       # 'results', 'hemibrain', 'malecns' in tests

Frame = namedtuple('Frame', 'calyx centre axes scales')
"""A calyx's own frame: `centre` (3,), `axes` (3 x 3, rows the principal axes of its PN->KC synapses, the long axis
first), `scales` (3,, the SD along each axis, for the radial index)."""


def _check_calyx(calyx: str) -> None:
    if calyx not in CALYCES:
        raise ValueError(f'calyx {calyx!r} not in {CALYCES}')


def malecns_dir() -> Path:
    """Pratyush's male-CNS tables (DIRS['malecns'] in tests)."""
    if 'malecns' in DIRS:
        return Path(DIRS['malecns'])
    from experiments import E97_glomerulus_claw_shares as E97
    return E97.malecns_dir()


def hemibrain_dir() -> Path:
    """Pratyush's hemibrain tables that the model's loader reads (DIRS['hemibrain'] in tests)."""
    if 'hemibrain' in DIRS:
        return Path(DIRS['hemibrain'])
    from experiments import E97_glomerulus_claw_shares as E97
    return E97.hemibrain_dir()


def results_dir() -> Path:
    """results/E160_coresponders/ in the shared directory (DIRS['results'] in tests)."""
    if 'results' in DIRS:
        d = Path(DIRS['results'])
        d.mkdir(parents=True, exist_ok=True)
        return d
    from kcq import harness as H
    return H.results_dir(EXPERIMENT)


def calyx_rule(synapse_table: pd.DataFrame, calyx: str) -> pd.DataFrame:
    """The rows of E97's PN->KC synapse table (`E97.pn_claw_synapses` form) that are `calyx`'s: the KC's side, and on
    the hemibrain both ends in the official calyx ROI (E97's DEFAULT_ROI, the loader's rule); no ROI rule on the male
    CNS (ruling 11)."""
    _check_calyx(calyx)
    brain, side = CALYX_OF[calyx]
    s = synapse_table[synapse_table['side'] == side]
    if brain == 'hemibrain':
        ca = f'CA({side})'
        s = s[(s['roi_pre'] == ca) & (s['roi_post'] == ca)]
    return s


def synapses(calyx: str, table: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """A calyx's PN->KC synapses: one row per synapse with x, y, z (post side, 8 nm voxels), the KC (kc_id, the
    bodyId_post), its claw (claw_id, Pratyush's corrected label; NaN or -1 where unassigned), its type (kc_subtype) and
    class (kc_class, the loader's 'g' / 'ab' / "a'b'", None otherwise), and the PN (pn_id, pn_type) with its bouton
    and glomerulus (the model's name, E97's rule; None where the loader drops the type).

    Args:
        calyx: one of CALYCES.
        table: E97's table (`E97.pn_claw_synapses(brain)` form, both sides); read through E97 if None.
    """
    from experiments import E97_glomerulus_claw_shares as E97
    _check_calyx(calyx)
    brain, _ = CALYX_OF[calyx]
    s = calyx_rule(E97.pn_claw_synapses(brain) if table is None else table, calyx)
    out = pd.DataFrame({'x': s['x_post'].to_numpy(dtype=float), 'y': s['y_post'].to_numpy(dtype=float),
                        'z': s['z_post'].to_numpy(dtype=float), 'kc_id': s['kc_id'].to_numpy(dtype=np.int64),
                        'claw_id': s['claw_id'].to_numpy(dtype=float), 'kc_subtype': s['kc_subtype'].to_numpy(),
                        'pn_id': s['pn_id'].to_numpy(dtype=np.int64), 'pn_type': s['pn_type'].to_numpy(),
                        'bouton_id': s['bouton_id'].to_numpy(dtype=float)})
    out['kc_class'] = [E97.kc_class_of(t) for t in out['kc_subtype']]
    out['glomerulus'] = E97._glomeruli_of_types(out['pn_type'], brain).to_numpy()
    return out


def _signed(axes: np.ndarray) -> np.ndarray:
    """Each row signed so that its component of largest magnitude is positive."""
    axes = np.array(axes, dtype=float)
    for i in range(axes.shape[0]):
        if axes[i, int(np.argmax(np.abs(axes[i])))] < 0:
            axes[i] = -axes[i]
    return axes


def calyx_frame(syn: pd.DataFrame, calyx: str) -> Frame:
    """The principal axes of a calyx's PN->KC synapse positions (`Frame`): the centre their centroid (each synapse one
    point), the axes the eigenvectors of their covariance by decreasing variance, each signed so that its component of
    largest magnitude is positive, the scales the SD (ddof 1) of the positions along each axis."""
    P = syn[['x', 'y', 'z']].to_numpy(dtype=float)
    if P.shape[0] < 4:
        raise ValueError(f'{calyx}: {P.shape[0]} synapses, too few for a frame')
    centre = P.mean(axis=0)
    w, v = np.linalg.eigh(np.cov(P, rowvar=False))
    order = np.argsort(w)[::-1]
    axes = _signed(v[:, order].T)
    scales = (P - centre) @ axes.T
    scales = scales.std(axis=0, ddof=1)
    return Frame(calyx, centre, axes, scales)


def frame_coordinates(points: np.ndarray, frame: Frame) -> np.ndarray:
    """Points (n x 3) in the frame's coordinates, each axis in units of its SD."""
    P = np.asarray(points, dtype=float).reshape(-1, 3)
    return ((P - frame.centre) @ np.asarray(frame.axes).T) / np.asarray(frame.scales)


def zone_cuts(coords: np.ndarray) -> Dict[str, List[float]]:
    """The cuts the lock sets on the calyx's own KCs: the terciles of the radial index ('radial') and the median of
    each frame coordinate ('half1', 'half2', 'half3')."""
    C = np.asarray(coords, dtype=float).reshape(-1, 3)
    r = np.sqrt(np.sum(C ** 2, axis=1))
    out = {'radial': [float(q) for q in np.quantile(r, [1 / 3, 2 / 3])]}
    for k in range(3):
        out[f'half{k + 1}'] = [float(np.median(C[:, k]))]
    return out


def sector_of(angle_deg: np.ndarray) -> np.ndarray:
    """The lock's four sectors of an angle in degrees (atan2(c3, c2)): a2_pos [-45, 45), a3_pos [45, 135), a2_neg
    [135, 180] and [-180, -135), a3_neg [-135, -45)."""
    a = np.asarray(angle_deg, dtype=float)
    out = np.empty(a.shape, dtype=object)
    out[(a >= -45) & (a < 45)] = 'a2_pos'
    out[(a >= 45) & (a < 135)] = 'a3_pos'
    out[(a >= 135) | (a < -135)] = 'a2_neg'
    out[(a >= -135) & (a < -45)] = 'a3_neg'
    return out


def zones(points: np.ndarray, frame: Frame, cuts: Optional[Mapping[str, Sequence[float]]] = None) -> pd.DataFrame:
    """Each point's zones: its radial third (core, middle, shell, cut at `cuts['radial']`, default the points' own
    terciles), its half along each axis (lo at or below `cuts['half<k>']`, default the points' own median), and its
    sector about the long axis (four), with its frame coordinates c1, c2, c3, radial index r and angle (degrees)."""
    C = frame_coordinates(points, frame)
    cuts = dict(zone_cuts(C)) if cuts is None else dict(cuts)
    r = np.sqrt(np.sum(C ** 2, axis=1))
    q1, q2 = [float(v) for v in cuts['radial']]
    radial = np.where(r <= q1, RADIAL_THIRDS[0], np.where(r <= q2, RADIAL_THIRDS[1], RADIAL_THIRDS[2]))
    out = pd.DataFrame({'zone_radial': radial})
    for k in range(3):
        m = float(cuts[f'half{k + 1}'][0])
        out[f'zone_half{k + 1}'] = np.where(C[:, k] <= m, HALF_LABELS[0], HALF_LABELS[1])
    angle = np.degrees(np.arctan2(C[:, 2], C[:, 1]))
    out['zone_sector'] = sector_of(angle)
    out['c1'], out['c2'], out['c3'] = C[:, 0], C[:, 1], C[:, 2]
    out['r'] = r
    out['angle'] = angle
    return out


def kc_places(syn: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Each KC's place (the centroid of its PN->KC synapses: x, y, z, with n_synapses, n_claws, kc_subtype and
    kc_class; index kc_id) and each claw's (the centroid of the claw's synapses, claws with a label of 0 or more:
    kc_id, claw_id, x, y, z, n_synapses)."""
    g = syn.groupby('kc_id')
    kcs = g[['x', 'y', 'z']].mean()
    kcs['n_synapses'] = g.size()
    kcs['kc_subtype'] = g['kc_subtype'].agg(lambda s: s.dropna().mode().iloc[0] if s.notna().any() else None)
    kcs['kc_class'] = g['kc_class'].agg(lambda s: s.dropna().mode().iloc[0] if s.notna().any() else None)
    cl = syn[syn['claw_id'].notna() & (syn['claw_id'] >= 0)]
    gc = cl.groupby(['kc_id', 'claw_id'])
    claws = gc[['x', 'y', 'z']].mean()
    claws['n_synapses'] = gc.size()
    claws = claws.reset_index()
    claws['claw_id'] = claws['claw_id'].astype(np.int64)
    kcs['n_claws'] = claws.groupby('kc_id').size().reindex(kcs.index).fillna(0).astype(int)
    return kcs, claws


def bouton_places(calyx: str, table: Optional[pd.DataFrame] = None,
                  glomeruli: Optional[Mapping[int, str]] = None) -> pd.DataFrame:
    """Each bouton's place (the centroid of its presynapses in Pratyush's PN synapse assignments, the calyx's rule:
    CA(R) on the hemibrain, the side on the male CNS) and its PN's glomerulus (`glomeruli`, by PN body ID; by default
    from the calyx's PN->KC synapses, E97's names); boutons without a label (-1) or a glomerulus left out.

    Args:
        calyx: one of CALYCES.
        table: the PN synapse assignments (Pratyush's columns: neuron, type, anatomical_bouton, x, y, z, roi, and
            side on the male CNS); read if None.
        glomeruli: PN body ID -> glomerulus; from `synapses(calyx)` if None.
    """
    _check_calyx(calyx)
    brain, side = CALYX_OF[calyx]
    if table is None:
        if brain == 'hemibrain':
            table = pd.read_parquet(hemibrain_dir() / HEMIBRAIN_PN_SYN_FILE)
        else:
            table = pd.read_parquet(malecns_dir() / f'PN_Synapse_Assignments_Male-CNS_{MALECNS_STAMP}.parquet')
    t = table[(table['type'] == 'pre') & table['anatomical_bouton'].notna() & (table['anatomical_bouton'] >= 0)]
    if brain == 'hemibrain':
        t = t[t['roi'] == f'CA({side})']
    else:
        t = t[t['side'] == SIDE_NAME[side]]
    if glomeruli is None:
        s = synapses(calyx)
        glomeruli = s.dropna(subset=['glomerulus']).groupby('pn_id')['glomerulus'].first().to_dict()
    g = t.groupby(['neuron', 'anatomical_bouton'])
    b = g[['x', 'y', 'z']].mean()
    b['n_presynapses'] = g.size()
    b = b.reset_index().rename(columns={'neuron': 'pn_id', 'anatomical_bouton': 'bouton_id'})
    b['bouton_id'] = b['bouton_id'].astype(np.int64)
    b['glomerulus'] = b['pn_id'].map(dict(glomeruli))
    return b[b['glomerulus'].notna()].reset_index(drop=True)


def _between_share(x: np.ndarray, codes: np.ndarray, n_groups: int) -> float:
    """The between-groups sum of squares of `x` over its total (one-way)."""
    tot = float(np.sum((x - x.mean()) ** 2))
    if tot <= 0:
        return float('nan')
    cnt = np.bincount(codes, minlength=n_groups)
    s = np.bincount(codes, weights=x, minlength=n_groups)
    ok = cnt > 0
    means = s[ok] / cnt[ok]
    return float(np.sum(cnt[ok] * (means - x.mean()) ** 2) / tot)


def glomerulus_position_share(boutons: pd.DataFrame, frame: Frame, n: int = N_PERMUTATIONS,
                              seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """Per axis, the share of the variance of the boutons' positions the glomerulus label explains, with the same
    under the labels permuted among boutons (mean and 95th percentile); 'all' the three axes' sums of squares pooled."""
    C = frame_coordinates(boutons[['x', 'y', 'z']].to_numpy(dtype=float), frame)
    codes, uniq = pd.factorize(boutons['glomerulus'])
    k = len(uniq)
    rng = np.random.default_rng(seed)

    def shares(cd):
        per = [_between_share(C[:, a], cd, k) for a in range(3)]
        tot = [float(np.sum((C[:, a] - C[:, a].mean()) ** 2)) for a in range(3)]
        pooled = float(np.nansum([p * t for p, t in zip(per, tot)]) / np.sum(tot))
        return per + [pooled]

    obs = shares(codes)
    perm = np.array([shares(rng.permutation(codes)) for _ in range(int(n))])
    rows = []
    for j, ax in enumerate(['1', '2', '3', 'all']):
        rows.append(dict(axis=ax, share=obs[j], perm_mean=float(perm[:, j].mean()),
                         perm_p95=float(np.percentile(perm[:, j], 95)), n_boutons=int(len(boutons)),
                         n_glomeruli=int(k), n_permutations=int(n)))
    return pd.DataFrame(rows)


def _mean_claw_spread(P: np.ndarray, codes: np.ndarray, n_kcs: int) -> float:
    """The mean over KCs (two or more claws) of the mean distance of a KC's claws from their centroid."""
    cnt = np.bincount(codes, minlength=n_kcs).astype(float)
    cen = np.stack([np.bincount(codes, weights=P[:, a], minlength=n_kcs) for a in range(3)], axis=1)
    ok = cnt > 0
    cen[ok] /= cnt[ok, None]
    d = np.sqrt(np.sum((P - cen[codes]) ** 2, axis=1))
    per = np.bincount(codes, weights=d, minlength=n_kcs)
    keep = cnt >= 2
    return float(np.mean(per[keep] / cnt[keep]))


def claw_spread(claws: pd.DataFrame, n: int = N_PERMUTATIONS, seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """The mean distance of a KC's claws from its centroid (the mean over KCs with two or more claws, in voxels and
    um), against claws permuted among KCs (each KC keeping its number of claws): the permutations' mean and 5th
    percentile."""
    P = claws[['x', 'y', 'z']].to_numpy(dtype=float)
    codes, uniq = pd.factorize(claws['kc_id'])
    k = len(uniq)
    rng = np.random.default_rng(seed)
    obs = _mean_claw_spread(P, codes, k)
    perm = np.array([_mean_claw_spread(P, rng.permutation(codes), k) for _ in range(int(n))])
    cnt = np.bincount(codes, minlength=k)
    return pd.DataFrame([dict(spread_vox=obs, perm_mean_vox=float(perm.mean()),
                              perm_p5_vox=float(np.percentile(perm, 5)), spread_um=obs * VOXEL_UM,
                              perm_mean_um=float(perm.mean()) * VOXEL_UM, ratio=obs / float(perm.mean()),
                              n_kcs=int(np.sum(cnt >= 2)), n_claws=int(len(claws)), n_permutations=int(n))])


MODULE_OF_RECORD = 'r0.1_s0'
MODULES_BESIDE: Tuple[str, ...] = ('k0.1_s0', 'r0.1_s1', 'r0.1_s2', 'r0.1_s3', 'r0.1_s4')


def modules_table(calyx: str) -> pd.DataFrame:
    """The male CNS's calyx module table of the calyx's side (Pratyush's Calyx_Modules_<Side>; units in um)."""
    _check_calyx(calyx)
    brain, side = CALYX_OF[calyx]
    if brain != 'malecns':
        raise ValueError(f'{calyx}: the calyx modules are the male CNS\'s only')
    return pd.read_parquet(malecns_dir() / f'Calyx_Modules_{SIDE_NAME[side]}_Male-CNS_{MALECNS_STAMP}.parquet')


def _module_pick(claws: pd.DataFrame, col: str) -> Tuple[str, float]:
    """One KC's module in column `col` (its claws' rows: n_synapses and the label): the label with the largest sum of
    n_synapses; ties among the tied labels the one holding the KC's largest claw, then the lower label. With its
    share of the KC's claw synapses."""
    sums = claws.groupby(col)['n_synapses'].sum()
    tot = float(sums.sum())
    top = sums[sums == sums.max()].index
    if len(top) > 1:
        c = claws[claws[col].isin(top)]
        big = c[c['n_synapses'] == c['n_synapses'].max()][col]
        top = sorted(pd.unique(big))
    lab = sorted(top)[0]
    return str(lab), (float(sums[lab]) / tot if tot > 0 else float('nan'))


def kc_modules(calyx: str, table: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The male CNS's modules per KC (index kc_id): `zone_module` (MODULE_OF_RECORD by the largest sum of n_synapses
    over the KC's claws; ties among the tied modules the one holding its largest claw, then the lower label) with its
    share `module_share`, and `module_<name>` for each of MODULES_BESIDE by the same rule (labels as strings).

    Args:
        calyx: 'malecns_left' or 'malecns_right'.
        table: the calyx's module table (Pratyush's columns: population, neuron, n_synapses and the label columns);
            read if None.
    """
    _check_calyx(calyx)
    if CALYX_OF[calyx][0] != 'malecns':
        raise ValueError(f'{calyx}: the calyx modules are the male CNS\'s only')
    t = modules_table(calyx) if table is None else table
    k = t[t['population'] == 'KC']
    rows = {}
    for kc, c in k.groupby('neuron'):
        lab, share = _module_pick(c, MODULE_OF_RECORD)
        row = {'zone_module': lab, 'module_share': share}
        for m in MODULES_BESIDE:
            row[f'module_{m}'] = _module_pick(c, m)[0]
        rows[int(kc)] = row
    out = pd.DataFrame.from_dict(rows, orient='index')
    out.index = pd.Index(out.index.astype(np.int64), name='kc_id')
    return out


def kc_zone_table(calyx: str, syn: pd.DataFrame, modules: Optional[pd.DataFrame] = None
                  ) -> Tuple[pd.DataFrame, Frame, Dict[str, List[float]], pd.DataFrame]:
    """The per-KC zone table of a calyx from its synapses (`synapses` form): kc_id, the zone columns (and on the male
    CNS zone_module with the module_* columns beside), then x, y, z, c1, c2, c3, r, angle, n_synapses, n_claws,
    kc_subtype and kc_class; with the frame, the cuts and the claws' places."""
    frame = calyx_frame(syn, calyx)
    kcs, claws = kc_places(syn)
    P = kcs[['x', 'y', 'z']].to_numpy(dtype=float)
    cuts = zone_cuts(frame_coordinates(P, frame))
    z = zones(P, frame, cuts)
    z.index = kcs.index
    out = pd.concat([z[list(ZONE_COLUMNS)], kcs[['x', 'y', 'z']], z[['c1', 'c2', 'c3', 'r', 'angle']],
                     kcs[['n_synapses', 'n_claws', 'kc_subtype', 'kc_class']]], axis=1)
    if modules is not None:
        out.insert(len(ZONE_COLUMNS), 'zone_module', modules['zone_module'].reindex(out.index))
        for c in [c for c in modules.columns if c != 'zone_module']:
            out[c] = modules[c].reindex(out.index)
    out = out.reset_index()
    out['kc_id'] = out['kc_id'].astype(np.int64)
    return out, frame, cuts, claws


def write_kc_zones(calyx: str, kc_zones: pd.DataFrame) -> Path:
    """zones_<calyx>.parquet in the results folder: one row per KC, kc_id and its zone labels."""
    _check_calyx(calyx)
    if kc_zones['kc_id'].duplicated().any():
        raise ValueError(f'{calyx}: duplicated kc_id in the zone table')
    bad = [c for c in kc_zones.columns if c.startswith('zone_') and c not in ZONE_COLUMNS + ('zone_module',)]
    if bad:
        raise ValueError(f'{calyx}: columns {bad} start with zone_ but are not zone families')
    p = results_dir() / f'zones_{calyx}.parquet'
    kc_zones.to_parquet(p, index=False)
    return p


def zone_families(kc_zones: pd.DataFrame) -> List[str]:
    """The zone families of a zone table (its columns that start with 'zone_', as `kc_classes` reads them)."""
    return [c for c in kc_zones.columns if c.startswith('zone_')]


def types_by_zone(kcs: pd.DataFrame, type_col: str = 'kc_class') -> pd.DataFrame:
    """The KC types' counts and shares in each zone: one row per zone family, zone and type, with n, the type's share
    of the zone (share_of_zone) and the zone's share of the type (share_of_type)."""
    rows = []
    t = kcs[type_col].fillna('none').astype(str)
    for fam in zone_families(kcs):
        z = kcs[fam]
        ct = pd.crosstab(z[z.notna()], t[z.notna()])
        for zone in ct.index:
            for typ in ct.columns:
                n = int(ct.loc[zone, typ])
                rows.append(dict(zone_family=fam, zone=str(zone), kc_type=typ, n=n,
                                 share_of_zone=n / max(int(ct.loc[zone].sum()), 1),
                                 share_of_type=n / max(int(ct[typ].sum()), 1)))
    return pd.DataFrame(rows)


def zone_counts(kcs: pd.DataFrame) -> pd.DataFrame:
    """The number of KCs in each zone of each family (no zone: 'none')."""
    rows = []
    for fam in zone_families(kcs):
        vc = kcs[fam].fillna('none').astype(str).value_counts().sort_index()
        for zone, n in vc.items():
            rows.append(dict(zone_family=fam, zone=zone, n_kcs=int(n)))
    return pd.DataFrame(rows)


def coresponders_by_zone(kc_zones: pd.DataFrame, w_tables: Mapping[str, pd.DataFrame], n: int = N_PERMUTATIONS,
                         seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """The model's co-responders by zone: disco's reading through part W's zone class (experiments/
    E160_coresponders.py, `kc_classes` with the zone tables), not part Z's."""
    raise NotImplementedError("the co-responders by zone are part W's zone class (disco's reading), not part Z's")


def _key(*parts) -> str:
    import re
    s = '_'.join(str(p) for p in parts if p is not None and str(p) != '')
    return re.sub(r'[^A-Za-z0-9]+', '_', s).strip('_').lower()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def check_lock_zones(lock: Mapping) -> None:
    """The lock's zones are the code's (E160_coresponders.ZONES); ValueError otherwise. Part Z changes no locked
    definition."""
    from experiments import E160_coresponders as C
    if lock.get('zones') != json.loads(json.dumps(C._jsonable(C.ZONES))):
        raise ValueError("the lock's zones differ from E160_coresponders.ZONES: part Z refuses")
    if lock.get('zones_script') != SCRIPT:
        raise ValueError(f"the lock's zones_script {lock.get('zones_script')!r} is not {SCRIPT}")


def input_files() -> Dict[str, Path]:
    """The files part Z reads."""
    from experiments import E97_glomerulus_claw_shares as E97
    hb, mc = hemibrain_dir(), malecns_dir()
    return {'hemibrain_pn_claw': hb / E97.HEMIBRAIN_PN_CLAW_FILE, 'hemibrain_pn_synapses': hb / HEMIBRAIN_PN_SYN_FILE,
            'malecns_pn_claw': mc / f'PNbouton-to-KCclaw_Connectivity_Male-CNS_{MALECNS_STAMP}.parquet',
            'malecns_pn_synapses': mc / f'PN_Synapse_Assignments_Male-CNS_{MALECNS_STAMP}.parquet',
            'malecns_modules_left': mc / f'Calyx_Modules_Left_Male-CNS_{MALECNS_STAMP}.parquet',
            'malecns_modules_right': mc / f'Calyx_Modules_Right_Male-CNS_{MALECNS_STAMP}.parquet'}


def score_part_z(lock: Mapping, rulings: Optional[Mapping] = None, log=print) -> dict:
    """Part Z from disco's lock (its zone definitions): the zone tables and the connectome tables above on the three
    calyces, written to the outputs (the module docstring). Reads no model and no co-response."""
    check_lock_zones(lock)
    from kcq import harness as H
    out_dir = results_dir()
    frames, positions, spreads, types, counts, summary = {}, [], [], [], [], {}
    for calyx in CALYCES:
        brain, _ = CALYX_OF[calyx]
        syn = synapses(calyx)
        mods = kc_modules(calyx) if brain == 'malecns' else None
        kz, frame, cuts, claws = kc_zone_table(calyx, syn, mods)
        path = write_kc_zones(calyx, kz)
        log(f'{calyx}: {len(kz)} KCs, {len(syn)} PN->KC synapses -> {path}', flush=True)
        frames[calyx] = dict(centre=frame.centre.tolist(), axes=np.asarray(frame.axes).tolist(),
                             scales=np.asarray(frame.scales).tolist(), cuts=cuts, n_synapses=int(len(syn)),
                             n_kcs=int(len(kz)), units='8 nm voxels',
                             calyx_rule=('both ends in CA(R) (E97, the loader)' if brain == 'hemibrain'
                                         else 'none: every synapse of the KC side (ruling 11, E97)'))
        b = bouton_places(calyx, glomeruli=syn.dropna(subset=['glomerulus']).groupby('pn_id')['glomerulus']
                          .first().to_dict())
        gp = glomerulus_position_share(b, frame)
        gp.insert(0, 'calyx', calyx)
        positions.append(gp)
        cs = claw_spread(claws)
        cs.insert(0, 'calyx', calyx)
        spreads.append(cs)
        tz = types_by_zone(kz)
        tz.insert(0, 'calyx', calyx)
        types.append(tz)
        zc = zone_counts(kz)
        zc.insert(0, 'calyx', calyx)
        counts.append(zc)
        summary[calyx] = dict(n_kcs=int(len(kz)), path=str(path),
                              counts={f: kz[f].fillna('none').astype(str).value_counts().sort_index().to_dict()
                                      for f in zone_families(kz)})
    tabs = {'part_z_positions.csv': pd.concat(positions, ignore_index=True),
            'part_z_claw_spread.csv': pd.concat(spreads, ignore_index=True),
            'part_z_types_by_zone.csv': pd.concat(types, ignore_index=True),
            'part_z_zone_counts.csv': pd.concat(counts, ignore_index=True)}
    keys = {'part_z_positions.csv': ('calyx', 'axis'), 'part_z_claw_spread.csv': ('calyx',),
            'part_z_types_by_zone.csv': ('calyx', 'zone_family', 'zone', 'kc_type'),
            'part_z_zone_counts.csv': ('calyx', 'zone_family', 'zone')}
    for name, df in tabs.items():
        df.insert(0, 'key', [_key(*[r[c] for c in keys[name]]) for _, r in df.iterrows()])
        df.to_csv(out_dir / name, index=False)
    (out_dir / 'part_z_frames.json').write_text(json.dumps(frames, indent=1) + '\n')
    prov = dict(experiment=EXPERIMENT, part=PART, script=SCRIPT, host=socket.gethostname().split('.')[0],
                time=time.strftime('%Y-%m-%d %H:%M'), commits=H.code_commits(), lock_sha256=lock.get('sha256'),
                rulings_sha256=(rulings or {}).get('sha256'),
                inputs={k: dict(path=str(p), sha256=_sha256_file(p)) for k, p in input_files().items()},
                n_permutations=N_PERMUTATIONS, permutation_seed=PERMUTATION_SEED,
                choices=dict(
                    calyx_rule='the calyx synapses as E97 reads them: hemibrain both ends in CA(R), male CNS none',
                    kcs="every KC with one or more of the calyx's PN->KC synapses; the cuts on all of them",
                    module_ties='among the tied modules the one holding the KC\'s largest claw, then the lower label',
                    module_share='module_share (not zone_module_share: kc_classes reads every zone_ column)',
                    coresponders="not read (part W's zone class, disco's)"),
                summary=summary)
    (out_dir / 'provenance_part_z.json').write_text(json.dumps(prov, indent=1, default=str) + '\n')
    log(f'part Z written to {out_dir}', flush=True)
    return prov


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('z',))
    ap.parse_args(argv)
    from experiments import E160_coresponders as C
    lock = C.require_lock()
    rulings = C.require_rulings()
    score_part_z(lock, rulings)


if __name__ == '__main__':
    main()

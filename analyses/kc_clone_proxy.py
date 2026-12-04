#!/usr/bin/env python3
"""A proxy for each KC's neuroblast clone (MBp1 to MBp4) from Pratyush's connectome tables, with its checks against
the literature's description of the clones, and the calyx's spatial partitions beside (Tom's request of 2026-12-04,
relayed by hal: "if you can find his data or figure out how to compute (/approximate, for now) what we need, i'm all
for it"; code by hal's code subagent, claude-opus-5-5).

Why: the hypothesis to test is that PNs' projections to particular calyx regions (an outer shell or an inner core,
quadrants, possibly tied to the clones) filter out co-responders that the model has and the flies do not. Pratyush's
tables carry no clone or lineage label, and no soma or cell body fibre position. This script asks how far the KCs'
dendrite positions alone can stand in for the clones, and writes, per KC, the best candidate label with its
confidence beside the purely spatial zones of E160's part Z (experiments/E160_calyx_zones.py, the one implementation
of the calyx's frame, places and zones). It reads no model response and no co-response.

What it reads: Pratyush's hemibrain tables (olfsysm's pyolfsysm/data/from_pratyush/2025-12-05/) and male CNS tables
(the shared directory's data/Male-CNS_Tom/), both through E160_calyx_zones (the PN->KC synapses as E97 reads them) and
his KC synapse assignments (for where each KC's skeleton is rooted). Only Pratyush's hemibrain and male CNS (CLAUDE.md,
"Connectome data").

The candidates, each on the three calyces (hemibrain, male CNS left, male CNS right):
- A, `joint`: one Gaussian mixture of four components on the places (frame coordinates in um) of every KC of the main
  calyx's types (ab-c, ab-m, ab-s, a'b', g-m);
- B, `by_class`: a four-component mixture per class of KC (ab-c with ab-m, ab-s, a'b', g-m) in the calyx's main plane
  (frame axes 1 and 2, um), each class's components matched to the ab-c/ab-m components (the clearest four groups,
  as in Li et al. 2020, Figure 5) by the smallest summed distance between centres; the record's proxy;
- C, `quadrants`: the four quadrants of the main plane, E160's halves along axes 1 and 2 (cut at the KCs' medians).
KCs of the accessory calyces and the embryonic types (ab-p, g-d, g-t, g-s1 to s4) and untyped KCs get no label.

The checks (from the literature; the note gives the sources):
- L1, every clone makes every KC type: each type's KCs split about evenly over the four groups (Cramer's V of group by
  type, and each type's smallest share in a group, 0.25 if even);
- L2, four groups of about equal size;
- L3, the groups occupy distinct calyx subregions: four components preferred by BIC within each class, silhouette;
- L4, somata in four clusters and cell body fibres in four bundles: not testable here (`roots` says why);
- L5, the two male calyces alike when the left is mirrored (centres matched, distances against the spread of centres);
- L6, stable over seeds and methods (adjusted Rand index against ten seeds, k-means and Ward).

Outputs (results/kc_clone_proxy/ in the shared directory): kc_clone_proxy.parquet and .csv (one row per KC and calyx:
calyx, kc_id, kc_subtype, the candidates' labels, clone_proxy with clone_proxy_confidence, quadrant_12, E160's zone
columns, frame coordinates; kc_id is the body ID of the calyx's table, the model's kc_id on the hemibrain wirings and
on E144's male calyces), criteria.csv, composition.csv, matching.csv, bilateral.csv, roots.csv, proxy_vs_zones.csv,
summary.json, provenance.json, and two figures (kc_types_in_calyx.png, clone_proxy_units.png).

Usage (from the repository root):
    ./venv/bin/python -u -m analyses.kc_clone_proxy
"""
from __future__ import annotations

import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

from experiments import E160_calyx_zones as Z

NAME = 'kc_clone_proxy'
SCRIPT = 'analyses/kc_clone_proxy.py'
N_GROUPS = 4
K_RANGE = tuple(range(1, 9))
SEED = 0
N_SEEDS = 10
N_INIT = 10
CONFIDENT = 0.9
# the classes of KC that the by-class candidate fits separately; the reference first
CLASSES: Dict[str, Tuple[str, ...]] = {'ab_cm': ('KCab-c', 'KCab-m'), 'ab_s': ('KCab-s',),
                                       'apbp': ("KCa'b'-ap1", "KCa'b'-ap2", "KCa'b'-m"), 'g_m': ('KCg-m',)}
REFERENCE = 'ab_cm'
MAIN_TYPES: Tuple[str, ...] = tuple(t for ts in CLASSES.values() for t in ts)
UNITS: Tuple[str, ...] = tuple(f'u{i + 1}' for i in range(N_GROUPS))
QUADRANTS: Dict[Tuple[str, str], str] = {('hi', 'hi'): 'q1', ('lo', 'hi'): 'q2', ('lo', 'lo'): 'q3', ('hi', 'lo'): 'q4'}
MIRROR = {'malecns_left': np.array([-1.0, 1.0, 1.0])}   # the left calyx's axis 1 points the other way anatomically
# figure colours (blues, magenta, violet: red and green are kept for good / bad; dataviz validator, all pairs)
UNIT_COLOURS = ('#0f4a96', '#ee7fac', '#519ced', '#6a4ce2')
NONE_COLOUR = '#c8c8c8'
DIRS: Dict[str, Path] = {}       # 'results' in tests


def results_dir() -> Path:
    if 'results' in DIRS:
        d = Path(DIRS['results'])
    else:
        from kcq import harness as H
        d = H.shared_dir() / 'results' / NAME
    d.mkdir(parents=True, exist_ok=True)
    return d


def class_of(subtype) -> Optional[str]:
    """The by-class candidate's class of a KC type (None outside the main calyx's types)."""
    for c, ts in CLASSES.items():
        if subtype in ts:
            return c
    return None


def frame_um(kz: pd.DataFrame, frame: Z.Frame, mirror: Optional[np.ndarray] = None) -> np.ndarray:
    """KC places in the calyx's frame, rotated but not scaled (um; 8 nm voxels), axis signs flipped by `mirror`."""
    U = (kz[['x', 'y', 'z']].to_numpy(dtype=float) - frame.centre) @ np.asarray(frame.axes).T * Z.VOXEL_UM
    return U * (np.ones(3) if mirror is None else np.asarray(mirror))


def ari(a, b) -> float:
    from sklearn.metrics import adjusted_rand_score
    return float(adjusted_rand_score(a, b))


def cramers_v(a: Sequence, b: Sequence) -> float:
    """Cramer's V of two labelings (0: independent; 1: one determines the other)."""
    ct = pd.crosstab(pd.Series(list(a)), pd.Series(list(b))).to_numpy(dtype=float)
    if min(ct.shape) < 2:
        return float('nan')
    n = ct.sum()
    e = ct.sum(1, keepdims=True) * ct.sum(0, keepdims=True) / n
    chi2 = float(np.sum((ct - e) ** 2 / e))
    return float(np.sqrt(chi2 / (n * (min(ct.shape) - 1))))


def gmm(X: np.ndarray, k: int = N_GROUPS, seed: int = SEED, n_init: int = N_INIT):
    from sklearn.mixture import GaussianMixture
    return GaussianMixture(k, covariance_type='full', n_init=n_init, random_state=seed).fit(X)


def cluster_checks(X: np.ndarray, labels: np.ndarray) -> dict:
    """L2, L3 and L6 for one fit: the BIC's best number of components (1 to 8), the silhouette at four, the group
    shares, and the adjusted Rand index of the fit against ten single-start seeds (median), k-means and Ward."""
    from sklearn.cluster import AgglomerativeClustering, KMeans
    from sklearn.metrics import silhouette_score
    bics = [gmm(X, k, n_init=3).bic(X) for k in K_RANGE]
    seeds = [gmm(X, N_GROUPS, seed=s, n_init=1).predict(X) for s in range(1, N_SEEDS + 1)]
    km = KMeans(N_GROUPS, n_init=20, random_state=SEED).fit(X).labels_
    wd = AgglomerativeClustering(N_GROUPS, linkage='ward').fit(X).labels_
    sh = np.bincount(labels, minlength=N_GROUPS) / len(labels)
    return dict(n=int(len(X)), best_k_bic=int(K_RANGE[int(np.argmin(bics))]),
                bic_4_minus_best=float(bics[K_RANGE.index(N_GROUPS)] - np.min(bics)),
                silhouette=float(silhouette_score(X, labels)), share_min=float(sh.min()), share_max=float(sh.max()),
                ari_seeds_median=float(np.median([ari(labels, s) for s in seeds])), ari_kmeans=ari(labels, km),
                ari_ward=ari(labels, wd))


def match_to(ref_centres: np.ndarray, centres: np.ndarray) -> np.ndarray:
    """The reference unit of each of `centres` (Hungarian assignment on the distances between centres)."""
    C = np.linalg.norm(ref_centres[:, None, :] - centres[None, :, :], axis=2)
    r, c = linear_sum_assignment(C)
    out = np.empty(len(centres), dtype=int)
    out[c] = r
    return out


def order_units(centres2: np.ndarray) -> np.ndarray:
    """A fixed order of four centres in the main plane: by angle about their mean, counter-clockwise from axis 1."""
    d = centres2 - centres2.mean(axis=0)
    ang = np.mod(np.arctan2(d[:, 1], d[:, 0]), 2 * np.pi)
    return np.argsort(ang)


def by_class(kz: pd.DataFrame, U: np.ndarray) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Candidate B: per class a four-component mixture in the main plane, matched to the reference class's units.
    Returns the per-KC labels and confidences (index as `kz`), the checks per class, the matching table and the
    reference centres (in unit order)."""
    st = kz['kc_subtype'].astype(str).to_numpy()
    cls = np.array([class_of(t) for t in st], dtype=object)
    P = U[:, :2]
    lab = pd.Series(None, index=kz.index, dtype=object)
    conf = pd.Series(np.nan, index=kz.index)
    rows, mrows = [], []
    ref_centres = None
    for c in CLASSES:
        s = cls == c
        X = P[s]
        g = gmm(X)
        raw = g.predict(X)
        post = g.predict_proba(X).max(axis=1)
        centres = np.array([X[raw == i].mean(axis=0) for i in range(N_GROUPS)])
        if c == REFERENCE:
            order = order_units(centres)
            ref_centres = centres[order]
            unit_of = np.empty(N_GROUPS, dtype=int)
            unit_of[order] = np.arange(N_GROUPS)
        else:
            unit_of = match_to(ref_centres, centres)
        lab[s] = [UNITS[unit_of[i]] for i in raw]
        conf[s] = post
        chk = cluster_checks(X, raw)
        chk.update(calyx_class=c, confident_share=float(np.mean(post >= CONFIDENT)))
        rows.append(chk)
        dref = np.linalg.norm(ref_centres[:, None] - ref_centres[None], axis=2)[np.triu_indices(N_GROUPS, 1)]
        for i in range(N_GROUPS):
            mrows.append(dict(kc_class=c, unit=UNITS[unit_of[i]],
                              centre_u1=float(centres[i, 0]), centre_u2=float(centres[i, 1]),
                              dist_to_reference_um=float(np.linalg.norm(centres[i] - ref_centres[unit_of[i]])),
                              reference_spacing_min_um=float(dref.min()),
                              reference_spacing_median_um=float(np.median(dref))))
    return (pd.DataFrame({'clone_proxy': lab, 'clone_proxy_confidence': conf}), pd.DataFrame(rows),
            pd.DataFrame(mrows), ref_centres)


def joint(kz: pd.DataFrame, U: np.ndarray) -> Tuple[pd.Series, dict]:
    """Candidate A: one four-component mixture on the 3D places of every main-calyx KC."""
    s = kz['kc_subtype'].isin(MAIN_TYPES).to_numpy()
    X = U[s]
    g = gmm(X)
    raw = g.predict(X)
    centres = np.array([X[raw == i, :2].mean(axis=0) for i in range(N_GROUPS)])
    order = order_units(centres)
    unit_of = np.empty(N_GROUPS, dtype=int)
    unit_of[order] = np.arange(N_GROUPS)
    lab = pd.Series(None, index=kz.index, dtype=object)
    lab[s] = [UNITS[unit_of[i]] for i in raw]
    chk = cluster_checks(X, raw)
    chk.update(calyx_class='all_main')
    return lab, chk


def quadrants(kz: pd.DataFrame, mirror: Optional[np.ndarray] = None) -> pd.Series:
    """Candidate C: E160's halves along axes 1 and 2 as the main plane's quadrants (q1 hi/hi, counter-clockwise), in
    the mirrored frame where `mirror` flips an axis (so that the male calyces' quadrants correspond)."""
    flip = {'lo': 'hi', 'hi': 'lo'}
    m = np.ones(3) if mirror is None else np.asarray(mirror)
    h1 = [flip[a] if m[0] < 0 else a for a in kz['zone_half1']]
    h2 = [flip[b] if m[1] < 0 else b for b in kz['zone_half2']]
    return pd.Series([QUADRANTS[(a, b)] for a, b in zip(h1, h2)], index=kz.index)


def composition_checks(labels: pd.Series, subtypes: pd.Series) -> dict:
    """L1 and L2 on one labeling of the main calyx's KCs: Cramer's V of group by type, each type's smallest and
    largest share in a group, and the groups' shares."""
    ok = labels.notna() & subtypes.isin(MAIN_TYPES)
    lab, st = labels[ok].astype(str), subtypes[ok].astype(str)
    ct = pd.crosstab(lab, st)
    share_of_type = ct / ct.sum(axis=0)
    sizes = ct.sum(axis=1) / ct.to_numpy().sum()
    return dict(n=int(ok.sum()), cramers_v_group_by_type=cramers_v(lab, st),
                type_share_min=float(share_of_type.to_numpy().min()),
                type_share_max=float(share_of_type.to_numpy().max()),
                group_share_min=float(sizes.min()), group_share_max=float(sizes.max()))


def composition_table(labels: pd.Series, subtypes: pd.Series) -> pd.DataFrame:
    ok = labels.notna()
    ct = pd.crosstab(labels[ok].astype(str), subtypes[ok].astype(str))
    out = ct.stack().rename('n').reset_index()
    out.columns = ['group', 'kc_subtype', 'n']
    out['share_of_type'] = out['n'] / out.groupby('kc_subtype')['n'].transform('sum')
    out['share_of_group'] = out['n'] / out.groupby('group')['n'].transform('sum')
    return out


def roots(calyx: str, kz: pd.DataFrame) -> dict:
    """L4: where each KC's skeleton root lies, from Pratyush's KC synapse assignments (every KC synapse near the calyx
    with its path distance to the root): the share of KCs whose distance grows toward the peduncle (rooted on the
    soma's side), the share with a synapse within 1 um of the root (rooted inside the calyx), the median smallest
    distance, and the number of the KCs' synapses in the peduncle ROI."""
    brain, side = Z.CALYX_OF[calyx]
    if brain == 'hemibrain':
        p = Z.hemibrain_dir() / 'KC_Synapse_Assignments_Hemibrain_2025-12-09-19-47-36.parquet'
        s = pd.read_parquet(p)
    else:
        p = Z.malecns_dir() / f'KC_Synapse_Assignments_Male-CNS_{Z.MALECNS_STAMP}.parquet'
        s = pd.read_parquet(p)
        s = s[s['side'] == Z.SIDE_NAME[side]]
    s = s[np.isfinite(s['dist_to_root'].to_numpy(dtype=float)) & s['neuron'].isin(kz['kc_id'])]
    ped = s['roi'].astype(str).str.startswith('PED')
    centre = kz[['x', 'y', 'z']].to_numpy(dtype=float).mean(axis=0)
    pdir = s.loc[ped, ['x', 'y', 'z']].to_numpy(dtype=float).mean(axis=0) - centre
    pdir /= np.linalg.norm(pdir)
    dots, dmins = [], []
    for _, d in s.groupby('neuron'):
        if len(d) < 20:
            continue
        P = d[['x', 'y', 'z']].to_numpy(dtype=float)
        y = d['dist_to_root'].to_numpy(dtype=float)
        A = np.c_[P - P.mean(axis=0), np.ones(len(P))]
        g = np.linalg.lstsq(A, y, rcond=None)[0][:3]
        dots.append(float(g @ pdir / np.linalg.norm(g)))
        dmins.append(float(y.min()))
    dots, dmins = np.array(dots), np.array(dmins) * Z.VOXEL_UM
    return dict(calyx=calyx, file=p.name, n_kcs=int(len(dots)), n_synapses_peduncle=int(ped.sum()),
                share_soma_side=float(np.mean(dots > 0.3)), share_peduncle_side=float(np.mean(dots < -0.3)),
                share_root_in_calyx=float(np.mean(dmins < 1.0)), median_min_dist_to_root_um=float(np.median(dmins)))


def bilateral(centres: Mapping[str, np.ndarray]) -> pd.DataFrame:
    """L5: the male CNS's left reference centres (mirrored) matched to the right's, against the right's spacing."""
    L, R = centres['malecns_left'], centres['malecns_right']
    C = np.linalg.norm(R[:, None] - L[None], axis=2)
    r, c = linear_sum_assignment(C)
    dR = np.linalg.norm(R[:, None] - R[None], axis=2)[np.triu_indices(N_GROUPS, 1)]
    return pd.DataFrame([dict(right_unit=UNITS[i], left_unit=UNITS[j], dist_um=float(C[i, j]),
                              same_order=bool(i == j), right_spacing_median_um=float(np.median(dR)))
                         for i, j in zip(r, c)])


def model_kc_ids() -> Optional[set]:
    """The hemibrain KC IDs of the model (the family's saved megamat run on the real wiring), None if not on hand."""
    try:
        from kcq import stage_readings as R
        run = R.load_step3_run('megamat_fitted_real')
        return set(int(k) for k in run.conditions['on']['spike_counts'].index.get_level_values('kc_id'))
    except Exception as e:      # the saved run is local to the hosts that ran E134
        print(f'model KC IDs not read ({type(e).__name__}: {e})', flush=True)
        return None


def figure_types(tables: Mapping[str, pd.DataFrame], path: Path) -> None:
    """Per calyx and KC type, the density of the KCs' places in the calyx's main plane (the male left mirrored)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    types = list(MAIN_TYPES)
    fig, axs = plt.subplots(len(tables), len(types), figsize=(2.6 * len(types), 2.6 * len(tables)),
                            sharex=True, sharey=True, constrained_layout=True)
    bx, by = np.linspace(-30, 30, 31), np.linspace(-22, 22, 23)
    for i, (calyx, t) in enumerate(tables.items()):
        for j, typ in enumerate(types):
            ax = axs[i, j]
            s = t['kc_subtype'] == typ
            ax.hist2d(t.loc[s, 'u1'], t.loc[s, 'u2'], bins=[bx, by], cmap='Blues')
            ax.set_aspect('equal')
            ax.set_title(f'{calyx}\n{typ} ({int(s.sum())} KCs)', fontsize=8)
            ax.tick_params(labelsize=7)
            if j == 0:
                ax.set_ylabel('frame axis 2 (um)', fontsize=8)
            if i == len(tables) - 1:
                ax.set_xlabel('frame axis 1 (um)', fontsize=8)
    fig.suptitle("KCs' places (centroid of their PN->KC synapses) in the calyx's main plane, by type "
                 "(the male CNS's left calyx mirrored on axis 1)", fontsize=10)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figure_units(tables: Mapping[str, pd.DataFrame], centres: Mapping[str, np.ndarray], path: Path) -> None:
    """Per calyx, the KCs' places in the main plane coloured by the by-class candidate's unit (grey: no label)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(CLASSES), len(tables), figsize=(4.2 * len(tables), 3.4 * len(CLASSES)),
                            sharex=True, sharey=True, constrained_layout=True)
    for j, (calyx, t) in enumerate(tables.items()):
        for i, c in enumerate(CLASSES):
            ax = axs[i, j]
            other = t['kc_class_group'] != c
            ax.scatter(t.loc[other, 'u1'], t.loc[other, 'u2'], s=2, c=NONE_COLOUR, linewidths=0)
            for u, col in zip(UNITS, UNIT_COLOURS):
                s = (t['kc_class_group'] == c) & (t['clone_proxy'] == u)
                ax.scatter(t.loc[s, 'u1'], t.loc[s, 'u2'], s=5, c=col, linewidths=0, label=u)
            for k, (x, y) in enumerate(centres[calyx]):
                ax.annotate(UNITS[k], (x, y), fontsize=8, ha='center', va='center',
                            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='0.4', lw=0.5))
            ax.set_aspect('equal')
            ax.set_title(f'{calyx}: {c}', fontsize=9)
            ax.tick_params(labelsize=7)
            if i == len(CLASSES) - 1:
                ax.set_xlabel('frame axis 1 (um)', fontsize=8)
            if j == 0:
                ax.set_ylabel('frame axis 2 (um)', fontsize=8)
        axs[0, j].legend(fontsize=7, markerscale=2, loc='upper right', frameon=False)
    fig.suptitle("Candidate B: each class's four groups, matched to the ab-c/ab-m groups (labels at their centres; "
                 "grey: KCs of the other classes; the male CNS's left calyx mirrored on axis 1)", fontsize=10)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main() -> dict:
    from kcq import harness as H
    out = results_dir()
    model_ids = model_kc_ids()
    tables, crit, comp, match, root_rows, vs_zones, centres = {}, [], [], [], [], [], {}
    for calyx in Z.CALYCES:
        syn = Z.synapses(calyx)
        mods = Z.kc_modules(calyx) if Z.CALYX_OF[calyx][0] == 'malecns' else None
        kz, frame, cuts, _ = Z.kc_zone_table(calyx, syn, mods)
        U = frame_um(kz, frame, MIRROR.get(calyx))
        b, bchk, bmatch, ref = by_class(kz, U)
        a, achk = joint(kz, U)
        t = kz.copy()
        t.insert(0, 'calyx', calyx)
        t['kc_class_group'] = [class_of(s) for s in t['kc_subtype']]
        t['clone_proxy'] = b['clone_proxy']
        t['clone_proxy_confidence'] = b['clone_proxy_confidence']
        t['clone_proxy_confident'] = t['clone_proxy_confidence'] >= CONFIDENT
        t['clone_joint'] = a
        t['quadrant_12'] = quadrants(kz, MIRROR.get(calyx))
        t['u1'], t['u2'], t['u3'] = U[:, 0], U[:, 1], U[:, 2]
        t['model_kc'] = (t['kc_id'].isin(model_ids) if (calyx == 'hemibrain' and model_ids is not None)
                         else pd.Series(pd.NA, index=t.index, dtype='boolean'))
        tables[calyx] = t
        centres[calyx] = ref
        for chk in bchk.to_dict('records'):
            crit.append(dict(calyx=calyx, candidate='by_class', **chk))
        crit.append(dict(calyx=calyx, candidate='joint', **achk))
        sub = t['kc_subtype'].astype(str)
        for cand, col in (('by_class', 'clone_proxy'), ('joint', 'clone_joint'), ('quadrants', 'quadrant_12')):
            lab = t[col].where(sub.isin(MAIN_TYPES))
            crit.append(dict(calyx=calyx, candidate=cand, calyx_class='composition', **composition_checks(lab, sub)))
            ct = composition_table(lab, sub)
            ct.insert(0, 'candidate', cand)
            ct.insert(0, 'calyx', calyx)
            comp.append(ct)
            for fam in Z.zone_families(t):
                ok = lab.notna() & t[fam].notna()
                vs_zones.append(dict(calyx=calyx, candidate=cand, zone_family=fam,
                                     ari=ari(lab[ok].astype(str), t.loc[ok, fam].astype(str)),
                                     cramers_v=cramers_v(lab[ok].astype(str), t.loc[ok, fam].astype(str))))
        bmatch.insert(0, 'calyx', calyx)
        match.append(bmatch)
        root_rows.append(roots(calyx, kz))
        print(f'{calyx}: {len(t)} KCs, {int(t["clone_proxy"].notna().sum())} labelled', flush=True)
    allk = pd.concat(tables.values(), ignore_index=True)
    allk.to_parquet(out / 'kc_clone_proxy.parquet', index=False)
    allk.to_csv(out / 'kc_clone_proxy.csv', index=False)
    tabs = {'criteria.csv': pd.DataFrame(crit), 'composition.csv': pd.concat(comp, ignore_index=True),
            'matching.csv': pd.concat(match, ignore_index=True), 'bilateral.csv': bilateral(centres),
            'roots.csv': pd.DataFrame(root_rows), 'proxy_vs_zones.csv': pd.DataFrame(vs_zones)}
    for name, df in tabs.items():
        df.to_csv(out / name, index=False)
    figure_types(tables, out / 'kc_types_in_calyx.png')
    figure_units(tables, centres, out / 'clone_proxy_units.png')
    summary = {c: dict(n_kcs=int(len(t)), n_labelled=int(t['clone_proxy'].notna().sum()),
                       n_confident=int(t['clone_proxy_confident'].sum()),
                       n_model_kcs_in_table=(int(t['model_kc'].sum()) if c == 'hemibrain' and model_ids is not None
                                             else None),
                       n_model_kcs=(len(model_ids) if c == 'hemibrain' and model_ids is not None else None),
                       units=t['clone_proxy'].value_counts().sort_index().to_dict())
               for c, t in tables.items()}
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    prov = dict(script=SCRIPT, host=socket.gethostname().split('.')[0], time=time.strftime('%Y-%m-%d %H:%M'),
                commits=H.code_commits(), zones_module=Z.SCRIPT, seed=SEED, n_seeds=N_SEEDS, n_init=N_INIT,
                classes={k: list(v) for k, v in CLASSES.items()}, reference=REFERENCE, confident=CONFIDENT,
                mirror={k: v.tolist() for k, v in MIRROR.items()},
                inputs={k: dict(path=str(p), sha256=Z._sha256_file(p)) for k, p in Z.input_files().items()})
    (out / 'provenance.json').write_text(json.dumps(prov, indent=1, default=str) + '\n')
    print(f'written to {out}', flush=True)
    return summary


if __name__ == '__main__':
    main()

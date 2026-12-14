#!/usr/bin/env python3
"""The breadth that weights the best family's APL: its distribution on the APL16 panel and on the other panels of the
stage target, what else marks the KCs it weights, and how well anything but their input identifies them (Tom's request
of 2026-12-14, in hal's terminal: "can you please make a report that shows the distribution of your breadth metric (the
one that determines APL weight scale) ... are there other means we (or the biology) would have of identifying these
KCs, or biasing the weights similarly?"). No simulation: saved runs and Pratyush's tables only.

The metric, as the family uses it (experiments/E10_joint_fit.py `bouton_base`, E83_cross_wiring_fit.py `wiring_parts`
and `BREADTH_K`, pyolfsysm.rebuild's `breadth_weights`):
- b, a KC's breadth: its spike count summed over the 16 odors of the APL16 input (the lab's ORN recordings of megamat's
  12 APL16 odors and validation2's paa, -aPine, euc and B-myr) in the bouton base at E3's tuned parameters with APL's
  output at 0 (wAPLKC = wAPLPN = 0), on the wiring at hand. It is the same 16 odors whatever panel the model is then run
  on. Read here from E161's one APL-off pass over the odors on hand (results/E161_kc_specific_gains/onhand/), whose APL16
  columns E161's identities checked to give the family's breadth exactly; checked again here against E161's saved
  factors;
- the weight factor ((b + 1) / mean(b + 1)) ** 2, the mean over the model's KCs, which multiplies each of the KC's
  claws' counted APL->KC weights (the exponent 2 was chosen on a grid in the first joint fit, E10 / E67's C2, not fitted
  continuously). KC->APL, APL->bouton and bouton->APL are not weighted. A KC's APL->KC weight is then its counted weight
  (the hemibrain's APL->KC synapses on its claws, normalized per claw; E161's K0 factors, `wAPLKC_kc`) times the factor.

What is read (all saved; see `sources`):
- per wiring (the family's eight: the hemibrain 'real', P1 to P4 claw permutations within type, M1 to M3 co-input matched
  re-draws), b and the counted weights from E161's saved factors and APL-off pass;
- the family's saved runs on each panel's input (E160's `setting_runs('family', ...)`: megamat E134's megamat_held,
  validation2 E136's family read, the mixtures E134's mixtures_held, APL16 E90's part B), read at E160's readings of
  record (`model_population`: the stage's curve, the flies' trial noise and criterion) and on raw counts (two or more
  spikes), with APL on and off;
- the flies' units at the same readings (E160's `flies_of`, `criterion_of`, `responses`): Yang's APL16 KCs (control
  flies, 11 recordings; APL output blocked (TNT), 8), Remy's megamat somata (4 flies), validation2's baseline flies (6,
  set k), the kiwi (7) and control (4) mixture sessions;
- labels of each KC that do not enter b: KC type and subtype and lineage (Pratyush's data/KC_Lineages-VH.csv,
  kcq.kc_lineages), calyx zone and position (E160's zones_hemibrain.parquet), APL<->KC synapses by compartment
  (Pratyush's APL unit tables, olfsysm's pyolfsysm/data/from_pratyush/2025-12-05/, APL_R, both sites in one ROI);
- the KC's input, which does: its claws' glomeruli (the run's claw metadata), its evoked claw drive over the APL16
  odors with APL off, the claws from E14's eight shared-drive glomeruli, its glomeruli's mean ORN response over the
  APL16 odors (H.apl16_orn_deltas());
- the sets: E171's N and X (experiments/E171_lock.json, base F) and E14's ester rule applied to the family's megamat
  APL-off run (E171's `ester_set`), beside H, the fewest KCs that hold half of the family's APL->KC weight.

Statistics: a categorical label's share of the variance of log(1 + b) (between-group over total sum of squares) against
200 permutations, plain and within KC type; a numeric one's Spearman correlation with b against 200 permutations within
KC type and claw number; five-fold cross-validated AUC of H from groups of features (logistic regression) and R^2 of
log(1 + b) (ridge); per glomerulus, the mean weight factor of its claws' KCs over that of all claws.

Outputs (the shared directory's results/kc_breadth_weighting/): kc_table.parquet (one row per KC and wiring), metric.csv,
panels.csv, panel_hist.csv, flies_hist.csv, correlates.csv, overlaps.csv, identify.csv, glomeruli.csv, summary.json,
provenance.json and the figures (fig_apl16_metric.png, fig_panel_<panel>.png, fig_correlates.png, fig_glomeruli.png,
fig_identify.png).

Usage (from the repository root):
    nice -n 10 ./venv/bin/python -u -m analyses.kc_breadth_weighting_report
"""
from __future__ import annotations

import hashlib
import json
import socket
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

NAME = 'kc_breadth_weighting'
SCRIPT = 'analyses/kc_breadth_weighting_report.py'
WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
REDRAWN: Tuple[str, ...] = WIRINGS[1:]
EXPONENT = 2.0                      # the family's breadth exponent (E83's BREADTH_K, E161's FAMILY_EXP)
SPIKES = 2.0                        # a model response: two or more spikes
N_PERM = 200
SEED = 0
N_FOLDS = 5
# E14's eight glomeruli with the most drive shared by the fruity and the small esters
E14_GLOMERULI: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
# the APL16 odors: megamat's twelve and validation2's four, as the onhand pass names their panels
APL16_MEGAMAT: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'ms')
APL16_V2: Tuple[str, ...] = ('paa', '-aPine', 'euc', 'B-myr')
APL16: Tuple[str, ...] = APL16_MEGAMAT + APL16_V2
LOBES: Tuple[str, ...] = ('gL(R)', 'aL(R)', 'bL(R)', "b'L(R)", "a'L(R)")
# b's bins for the figure (lower edges; the last open)
B_EDGES: Tuple[int, ...] = (0, 1, 2, 3, 5, 9, 17, 33, 65)
# the panels: their label, the family's input, the readings by condition, the onhand pass's session prefix, the flies
PANELS: Dict[str, dict] = {
    'apl16': dict(label='the APL16 panel', input='apl16', readings={'on': 'apl16/on', 'off': 'apl16/off'},
                  session=None, flies={'on': 'control flies (Yang, 11 recordings)',
                                       'off': 'APL output blocked (TNT) (Yang, 8 recordings)'}),
    'megamat': dict(label='megamat', input='megamat', readings={'on': 'megamat/kc_soma'}, session='megamat',
                    flies={'on': "flies (Remy's megamat somata, 4 flies)"}),
    'validation2': dict(label='validation2', input='validation2', readings={'on': 'validation2/k'},
                        session='validation2', flies={'on': "validation2's baseline flies (6)"}),
    'kmix': dict(label='the kiwi mixtures', input='mixtures', readings={'on': 'kmix'}, session='kiwi',
                 flies={'on': 'kiwi mixture sessions (7 flies)'}),
    'cmix': dict(label='the control mixtures', input='mixtures', readings={'on': 'cmix'}, session='control',
                 flies={'on': 'control mixture sessions (4 flies)'}),
}
# the KCs' classes by b, for the panels' second plot
B_CLASSES: Tuple[str, ...] = ('b = 0', 'b > 0, outside H90', 'H90, outside H', 'H')
# H: the fewest KCs that hold half of the family's APL->KC weight; H90 the same for 90 %
H_SHARES: Dict[str, float] = {'in_H': 0.5, 'in_H90': 0.9}
# colors (Tom's rules: no red, green or orange for categories)
BLUE, LIGHT_BLUE, AQUA, VIOLET, MAGENTA, GREY = '#257de0', '#9dc8f7', '#00a888', '#6a4ce2', '#e24d8b', '#8c8c8c'

_C: Dict[object, object] = {}


# ---------------------------------------------------------------------------
# pure functions (tested in test/test_kc_breadth_weighting.py)

def breadth_factor(b: pd.Series, k: float = EXPONENT) -> pd.Series:
    """((b + 1) / mean(b + 1)) ** k over the KCs of `b` (pyolfsysm.rebuild.breadth_weights' factor, per KC)."""
    bp1 = b.astype(float) + 1.0
    return (bp1 / bp1.mean()) ** float(k)


def half_weight_set(w: pd.Series, share: float = 0.5) -> List:
    """The fewest KCs (largest weights first, ties by index order) whose weights sum to `share` or more of the total."""
    s = w.astype(float).sort_values(ascending=False, kind='mergesort')
    tot = float(s.sum())
    if not tot > 0:
        return []
    n = int(np.searchsorted(np.cumsum(s.to_numpy()), share * tot - 1e-12 * tot, side='left')) + 1
    return list(s.index[:n])


def lorenz(w: Sequence[float]) -> Tuple[np.ndarray, np.ndarray]:
    """(fraction of KCs, cumulative share of the total) with the KCs sorted by weight, largest first; both start at 0."""
    x = np.sort(np.asarray(w, dtype=float))[::-1]
    c = np.concatenate([[0.0], np.cumsum(x) / x.sum()])
    return np.arange(len(x) + 1) / len(x), c


def gini(w: Sequence[float]) -> float:
    """The Gini coefficient of non-negative weights (0 even, towards 1 all on one KC)."""
    x = np.sort(np.asarray(w, dtype=float))
    n = len(x)
    if n == 0 or x.sum() <= 0:
        return float('nan')
    return float((2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum()))


def odors_hist(n_odors: Sequence[float], n_max: int) -> np.ndarray:
    """The fraction of units responding to 0, 1, ..., n_max odors (NaN units left out)."""
    k = np.asarray(n_odors, dtype=float)
    k = k[np.isfinite(k)].astype(int)
    if len(k) == 0:
        return np.full(n_max + 1, np.nan)
    return np.bincount(np.clip(k, 0, n_max), minlength=n_max + 1)[: n_max + 1] / len(k)


def strata_groups(strata: Sequence) -> List[np.ndarray]:
    """The positions of each stratum's members (strata given per unit)."""
    codes, _ = pd.factorize(pd.Series(list(strata)).astype(str))
    return [np.flatnonzero(codes == c) for c in range(codes.max() + 1)] if len(codes) else []


def permute_within(n: int, groups: Optional[List[np.ndarray]], rng: np.random.Generator) -> np.ndarray:
    """A permutation of range(n) that moves units only within their group (all of them together if `groups` is None)."""
    if groups is None:
        return rng.permutation(n)
    p = np.arange(n)
    for g in groups:
        p[g] = g[rng.permutation(len(g))]
    return p


def variance_share(codes: np.ndarray, y: np.ndarray) -> float:
    """The between-group sum of squares of `y` over its total (codes 0..G-1 per unit)."""
    tot = float(np.sum((y - y.mean()) ** 2))
    if tot <= 0:
        return float('nan')
    G = int(codes.max()) + 1
    n = np.bincount(codes, minlength=G).astype(float)
    s = np.bincount(codes, weights=y, minlength=G)
    ok = n > 0
    return float(np.sum(s[ok] ** 2 / n[ok]) - len(y) * y.mean() ** 2) / tot


def categorical_test(feature: pd.Series, y: pd.Series, strata: Optional[pd.Series] = None, n_perm: int = N_PERM,
                     seed: int = SEED) -> dict:
    """A label's share of the variance of `y` (over the units with both), with its permutations' 95th percentile, the
    label permuted among all units and (with `strata`) within each stratum."""
    df = pd.DataFrame({'f': feature, 'y': y, 's': strata if strata is not None else 0}).dropna()
    codes, uniq = pd.factorize(df['f'].astype(str), sort=True)
    yy = df['y'].to_numpy(dtype=float)
    share = variance_share(codes, yy)
    rng = np.random.default_rng(seed)
    plain = np.array([variance_share(codes[rng.permutation(len(codes))], yy) for _ in range(n_perm)])
    out = dict(stat='variance share', value=share, null_p95=_pct(plain, 95), null_mean=_mean(plain),
               n_units=int(len(yy)), n_groups=int(len(uniq)))
    if strata is not None:
        groups = strata_groups(df['s'])
        within = np.array([variance_share(codes[permute_within(len(codes), groups, rng)], yy) for _ in range(n_perm)])
        out.update(null_within_p95=_pct(within, 95), null_within_mean=_mean(within))
    return out


def _pct(x: np.ndarray, q: float) -> float:
    return float(np.percentile(x, q)) if len(x) else float('nan')


def _mean(x: np.ndarray) -> float:
    return float(np.mean(x)) if len(x) else float('nan')


def _ranks(x: np.ndarray) -> np.ndarray:
    return pd.Series(x).rank(method='average').to_numpy(dtype=float)


def numeric_test(feature: pd.Series, y: pd.Series, strata: Optional[pd.Series] = None, n_perm: int = N_PERM,
                 seed: int = SEED) -> dict:
    """Spearman's correlation of a numeric feature with `y` (over the units with both), with the 2.5th and 97.5th
    percentiles of the same with the feature permuted within each stratum (all units together without `strata`)."""
    df = pd.DataFrame({'f': feature, 'y': y, 's': strata if strata is not None else 0}).dropna()
    rf, ry = _ranks(df['f'].to_numpy(dtype=float)), _ranks(df['y'].to_numpy(dtype=float))
    rf, ry = rf - rf.mean(), ry - ry.mean()
    den = np.sqrt((rf ** 2).sum() * (ry ** 2).sum())
    if not den > 0:
        return dict(stat='Spearman', value=float('nan'), null_lo=float('nan'), null_hi=float('nan'),
                    n_units=int(len(df)))
    rho = float(rf.dot(ry) / den)
    rng = np.random.default_rng(seed)
    groups = strata_groups(df['s']) if strata is not None else None
    perms = np.array([rf[permute_within(len(rf), groups, rng)].dot(ry) / den for _ in range(n_perm)])
    return dict(stat='Spearman', value=rho, null_lo=_pct(perms, 2.5), null_hi=_pct(perms, 97.5), n_units=int(len(df)))


def cv_scores(X: np.ndarray, target: np.ndarray, y_cont: np.ndarray, seed: int = SEED, n_folds: int = N_FOLDS
              ) -> Tuple[float, float]:
    """(cross-validated AUC of a binary `target`, by an L2 logistic regression on standardized `X`; cross-validated
    R^2 of `y_cont`, by ridge regression with its penalty chosen within each training fold)."""
    from sklearn.linear_model import LogisticRegression, RidgeCV
    from sklearn.metrics import r2_score, roc_auc_score
    from sklearn.model_selection import KFold, StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    X = np.asarray(X, dtype=float)
    t = np.asarray(target, dtype=int)
    yc = np.asarray(y_cont, dtype=float)
    p = np.zeros(len(t))
    for tr, te in StratifiedKFold(n_folds, shuffle=True, random_state=seed).split(X, t):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000, class_weight='balanced'))
        m.fit(X[tr], t[tr])
        p[te] = m.predict_proba(X[te])[:, 1]
    q = np.zeros(len(yc))
    for tr, te in KFold(n_folds, shuffle=True, random_state=seed).split(X):
        m = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 4, 15)))
        m.fit(X[tr], yc[tr])
        q[te] = m.predict(X[te])
    return float(roc_auc_score(t, p)), float(r2_score(yc, q))


def b_class(b: pd.Series, in_h: pd.Series, in_h90: pd.Series) -> pd.Series:
    """Each KC's class (B_CLASSES): silent on the APL16 odors without APL (b = 0), b > 0 outside H90, in H90 but not H,
    and H (H inside H90 by construction)."""
    out = pd.Series('b > 0, outside H90', index=b.index, dtype=object)
    out[b == 0] = 'b = 0'
    out[in_h90.astype(bool)] = 'H90, outside H'
    out[in_h.astype(bool)] = 'H'
    return out


# ---------------------------------------------------------------------------
# loaders (saved data only)

def _e160():
    from experiments import E160_coresponders as C
    return C


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 22), b''):
            h.update(blk)
    return h.hexdigest()


def onhand_path(wiring: str) -> Path:
    return H.shared_dir() / 'results' / _e161().EXPERIMENT / 'onhand' / f'{wiring}_off_spike_counts.parquet'


def factors_path(wiring: str) -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / _e161().EXPERIMENT / 'read' / f'K0_megamat_{wiring}_factors.parquet'


def onhand_counts(wiring: str) -> pd.DataFrame:
    """E161's APL-off pass of the family's base over the 55 stimuli on hand (KCs x 'session|abbrev @ conc'), by kc_id."""
    x = pd.read_parquet(onhand_path(wiring))
    x.index = pd.Index(np.asarray(x.index.get_level_values('kc_id')), name='kc_id')
    return x


def stimulus_abbrev(col: str) -> Tuple[str, str]:
    """('session', 'abbrev') of an onhand column 'session|abbrev @ conc'."""
    sess, rest = col.split('|', 1)
    return sess, rest.split(' @')[0]


def apl16_columns(cols: Sequence[str]) -> List[str]:
    """The APL16 input's 16 columns of the onhand pass: megamat's twelve APL16 odors and validation2's four."""
    out = []
    for c in cols:
        s, a = stimulus_abbrev(c)
        if (s == 'megamat' and a in APL16_MEGAMAT) or (s == 'validation2' and a in APL16_V2):
            out.append(c)
    if len(out) != 16:
        raise RuntimeError(f'{len(out)} APL16 columns in the onhand pass, not 16')
    return out


def session_columns(cols: Sequence[str], session: str, drop_apl16: bool = False) -> List[str]:
    """A session's columns of the onhand pass, optionally without any stimulus whose abbreviation is an APL16 odor."""
    return [c for c in cols if stimulus_abbrev(c)[0] == session and not (drop_apl16 and stimulus_abbrev(c)[1] in APL16)]


def family_run(inp: str, wiring: str):
    """The family's saved run on an input (E160's `setting_runs('family', ...)`)."""
    k = ('run', inp, wiring)
    if k not in _C:
        runs = _e160().setting_runs('family', inp, [wiring])
        if wiring not in runs:
            raise FileNotFoundError(f"the family's {inp} run on {wiring} is not saved")
        _C[k] = runs[wiring]
    return _C[k]


def run_counts(run, cond: str, odors: Sequence[str]) -> pd.DataFrame:
    """A saved run's spike counts in a condition on `odors` (abbreviations), by kc_id."""
    s = H.abbrev_columns(run.conditions[cond]['spike_counts'])
    s.index = pd.Index(np.asarray(s.index.get_level_values('kc_id')), name='kc_id')
    return s[list(odors)].astype(float)


def apl_synapse_counts() -> Tuple[pd.DataFrame, dict]:
    """Per hemibrain KC, APL<->KC synapses by compartment (Pratyush's APL unit tables, APL_R, both sites in one ROI):
    apl_to_kc_{calyx,peduncle,lobes,all} and kc_to_apl_{...}; and a record of the files."""
    from pyolfsysm import mb_model as M
    cols, rec = {}, {}
    for direction, (kc_col, inst) in {'APL>KC': ('bodyId_post', 'instance_pre'),
                                      'KC>APL': ('bodyId_pre', 'instance_post')}.items():
        p = M.prat_hemibrain_seg_dir / M.APL_KC_SYNAPSE_TABLES[direction]
        t = pd.read_parquet(p, columns=[kc_col, inst, 'roi_pre', 'roi_post'])
        t = t[(t[inst] == 'APL_R') & (t.roi_pre == t.roi_post)]
        name = 'apl_to_kc' if direction == 'APL>KC' else 'kc_to_apl'
        g = t.groupby(kc_col)
        cols[f'{name}_calyx'] = t[t.roi_pre == 'CA(R)'].groupby(kc_col).size()
        cols[f'{name}_peduncle'] = t[t.roi_pre == 'PED(R)'].groupby(kc_col).size()
        cols[f'{name}_lobes'] = t[t.roi_pre.isin(LOBES)].groupby(kc_col).size()
        cols[f'{name}_all'] = g.size()
        rec[direction] = dict(path=str(p), sha256=_sha256_file(p))
    out = pd.DataFrame(cols).fillna(0.0)
    out.index.name = 'kc_id'
    return out, rec


def labels_table() -> Tuple[pd.DataFrame, dict]:
    """Per hemibrain KC: kc_subtype and lineage (kcq.kc_lineages), the zones and place of E160's part Z
    (zone_radial, zone_sector, x, y, z, r), and its APL<->KC synapse counts; with a record of the files."""
    from kcq import kc_lineages as L
    lin = L.load_kc_lineages()
    zp = H.shared_dir() / 'results' / 'E160_coresponders' / 'zones_hemibrain.parquet'
    z = pd.read_parquet(zp).set_index('kc_id')
    syn, srec = apl_synapse_counts()
    idx = lin.index.union(z.index).union(syn.index)
    out = pd.DataFrame(index=idx)
    out['kc_subtype'] = lin['kc_subtype'].reindex(idx).fillna(z['kc_subtype'].reindex(idx))
    out['lineage'] = lin['lineage'].reindex(idx)
    for c in ('zone_radial', 'zone_sector', 'x', 'y', 'z', 'r'):
        out[c] = z[c].reindex(idx)
    out = out.join(syn.reindex(idx).fillna(0.0))
    rec = dict(lineages=dict(path=str(lin.attrs.get('path')), sha256=lin.attrs.get('sha256')),
               zones=dict(path=str(zp), sha256=_sha256_file(zp)), synapses=srec)
    return out, rec


def glomerulus_orn_strength() -> pd.Series:
    """Per glomerulus, its mean ORN response (delta spikes / s) over the APL16 input's 16 odors."""
    o = H.apl16_orn_deltas()
    return o.mean(axis=1).rename('orn_mean')


# ---------------------------------------------------------------------------
# the per-wiring table

def kc_table(wiring: str, labels: pd.DataFrame, orn_mean: pd.Series, sets171: Mapping) -> Tuple[pd.DataFrame, dict]:
    """One row per model KC (index kc_id) on a wiring: the metric, the counted and weighted APL->KC weights, the
    KC's input and labels, the sets, and its number of odors on every panel (the family's runs, raw counts, APL on and
    off; the base's APL-off spike counts on each session's stimuli). Returns (table, the claw x glomerulus counts, a
    record of the runs read)."""
    C = _e160()
    from experiments import E171_oracle_coresponders_stages as E171
    fac = pd.read_parquet(factors_path(wiring))
    oh = onhand_counts(wiring).reindex(fac.index)
    a16 = apl16_columns(oh.columns)
    t = pd.DataFrame(index=fac.index)
    t['wiring'] = wiring
    t['kc_type'] = fac['kc_type'].astype(str)
    t['n_claws'] = fac['n_claws'].astype(int)
    t['b'] = oh[a16].sum(axis=1)
    if not np.allclose(t['b'].to_numpy(), fac['breadth'].to_numpy()):
        raise RuntimeError(f"{wiring}: the onhand pass's APL16 sums are not E161's saved breadth")
    t['n_odors_apl16_base_off'] = (oh[a16] >= SPIKES).sum(axis=1)
    t['factor'] = breadth_factor(t['b'])
    t['w_counted'] = fac['wAPLKC_kc'].astype(float)
    t['w_family'] = t['w_counted'] * t['factor']
    t['kcapl_counted'] = fac['wKCAPL_kc'].astype(float)
    t['threshold'] = fac['threshold'].astype(float)
    for col, share in H_SHARES.items():
        t[col] = t.index.isin(half_weight_set(t['w_family'], share))
    # the base's APL-off spikes on each session's stimuli (all of them, and without the APL16 abbreviations)
    for key, spec in PANELS.items():
        if spec['session'] is None:
            continue
        t[f'base_off_{key}_all'] = oh[session_columns(oh.columns, spec['session'])].sum(axis=1)
        t[f'base_off_{key}_new'] = oh[session_columns(oh.columns, spec['session'], drop_apl16=True)].sum(axis=1)
    rec = {}
    # the family's runs: odors per KC on each panel's reading odors, raw counts, APL on and off
    for key, spec in PANELS.items():
        run = family_run(spec['input'], wiring)
        od = C.reading_odors(spec['readings']['on'])
        for cond in ('on', 'off'):
            s = run_counts(run, cond, od).reindex(t.index)
            t[f'n_{key}_{cond}'] = (s >= SPIKES).sum(axis=1)
        rec[key] = dict(tag=run.tag, source=getattr(run, 'source', None), odors=list(od))
    # the input: claws' glomeruli and evoked drive over the APL16 odors with APL off (the family's APL16 run)
    from kcq import stage_readings as R
    run16 = family_run('apl16', wiring)
    X = R.stage_changes(run16, 'kc_claw', 'off', list(APL16))
    D = np.clip(X.to_numpy(dtype=float), 0.0, None)
    kc_of = np.asarray(run16.meta['kc_of_claw'])
    glom = np.asarray(run16.meta['claw_glomerulus']).astype(str)
    if len(kc_of) != D.shape[0]:
        raise RuntimeError(f'{wiring}: {len(kc_of)} claws in the metadata, {D.shape[0]} in the claw table')
    claw_kc_ids = np.asarray(X.index.get_level_values('kc_id'))
    if not np.array_equal(claw_kc_ids.astype(str), kc_of.astype(str)):
        raise RuntimeError(f"{wiring}: the claw table's KCs are not the metadata's")
    per_claw = pd.DataFrame({'kc_id': kc_of, 'glomerulus': glom, 'drive': D.sum(axis=1) / D.shape[1],
                             'lead_score': D.sum(axis=1)})
    per_claw['orn_mean'] = per_claw['glomerulus'].map(orn_mean)
    g = per_claw.groupby('kc_id')
    t['drive_apl16'] = g['drive'].sum().reindex(t.index)
    t['lead_glomerulus'] = per_claw.loc[g['lead_score'].idxmax(), ['kc_id', 'glomerulus']].set_index('kc_id')[
        'glomerulus'].reindex(t.index)
    t.loc[g['lead_score'].max().reindex(t.index).fillna(0) <= 0, 'lead_glomerulus'] = np.nan
    t['e14_claws'] = per_claw.assign(e=per_claw['glomerulus'].isin(E14_GLOMERULI)).groupby('kc_id')['e'].sum(
        ).reindex(t.index).fillna(0).astype(int)
    t['glom_orn_mean'] = g['orn_mean'].mean().reindex(t.index)
    t['n_glomeruli'] = g['glomerulus'].nunique().reindex(t.index)
    if not (g.size().reindex(t.index).to_numpy() == t['n_claws'].to_numpy()).all():
        raise RuntimeError(f"{wiring}: the run's claws per KC are not E161's n_claws")
    claws = per_claw.groupby(['kc_id', 'glomerulus']).size().unstack(fill_value=0).reindex(t.index).fillna(0)
    rec['claws'] = dict(tag=run16.tag, n_claws=int(len(kc_of)), n_glomeruli=int(claws.shape[1]))
    # labels that do not enter b
    lab = labels.reindex(t.index)
    t = t.join(lab)
    t['kc_subtype'] = t['kc_subtype'].fillna(t['kc_type'])
    # the sets
    t['in_X'] = t.index.isin(sets171['F'][wiring]['X'])
    t['in_N'] = t.index.isin(sets171['F'][wiring]['N'])
    mm = family_run('megamat', wiring)
    off = E171.responds(mm.conditions['off']['spike_counts'])
    t['in_E14'] = t.index.isin(E171.ester_set(off))
    t['strata'] = t['kc_type'] + '|' + t['n_claws'].astype(str)
    return t, claws, rec


# ---------------------------------------------------------------------------
# the statistics per wiring

CATEGORICAL: Dict[str, str] = {
    'kc_type': 'KC type (3)', 'kc_subtype': 'KC subtype', 'lineage': 'lineage (MBp1 to MBp4)',
    'zone_radial': 'calyx zone, radial thirds', 'zone_sector': 'calyx zone, sectors',
    'n_claws_class': 'claw number', 'lead_glomerulus': 'lead glomerulus (APL16, APL off)',
}
NUMERIC: Dict[str, str] = {
    'n_claws': 'claws', 'n_glomeruli': 'distinct glomeruli among its claws', 'drive_apl16': 'evoked claw drive, APL16 odors',
    'e14_claws': "claws from E14's eight shared-drive glomeruli", 'glom_orn_mean': "its glomeruli's mean ORN response",
    'threshold': "the model's threshold (rises with spontaneous input)",
    'w_counted': 'counted APL->KC, the model\'s claws', 'w_counted_per_claw': 'counted APL->KC per claw',
    'apl_to_kc_calyx': 'APL->KC synapses, calyx', 'apl_to_kc_peduncle': 'APL->KC synapses, peduncle',
    'apl_to_kc_lobes': 'APL->KC synapses, lobes', 'kcapl_counted': "counted KC->APL, the model's claws",
    'kc_to_apl_calyx': 'KC->APL synapses, calyx', 'kc_to_apl_lobes': 'KC->APL synapses, lobes', 'r': 'radial position in the calyx',
}
# what enters b (the KC's input) and what does not (a label of the cell)
INPUT_SIDE = {'n_claws', 'n_claws_class', 'n_glomeruli', 'drive_apl16', 'e14_claws', 'glom_orn_mean', 'threshold',
              'lead_glomerulus'}


def correlates(t: pd.DataFrame) -> pd.DataFrame:
    """Every feature's statistic against log(1 + b) and the number of APL16 odors (base, APL off) on one wiring, with
    its nulls (`categorical_test`, within KC type; `numeric_test`, within KC type and claw number, or within type for
    the claws)."""
    y = np.log1p(t['b'])
    y2 = t['n_odors_apl16_base_off'].astype(float)
    t = t.assign(n_claws_class=t['n_claws'].clip(upper=10).astype(str),
                 w_counted_per_claw=t['w_counted'] / t['n_claws'])
    rows = []
    for f, label in CATEGORICAL.items():
        strata = None if f == 'kc_type' else t['kc_type']
        r = categorical_test(t[f], y, strata)
        r2 = categorical_test(t[f], y2, None, n_perm=0)
        rows.append(dict(feature=f, label=label, kind='categorical', side='input' if f in INPUT_SIDE else 'label',
                         value_n_odors=r2['value'], **r))
    for f, label in NUMERIC.items():
        strata = t['kc_type'] if f in ('n_claws', 'n_glomeruli') else t['strata']
        r = numeric_test(t[f], y, strata)
        rows.append(dict(feature=f, label=label, kind='numeric', side='input' if f in INPUT_SIDE else 'label', **r))
    out = pd.DataFrame(rows)
    out.insert(0, 'wiring', t['wiring'].iloc[0])
    return out


def overlaps(t: pd.DataFrame) -> pd.DataFrame:
    """For H, E171's X and N and E14's ester rule: size, share of the KCs, of the counted and of the family's APL->KC
    weight, mean b, the share of each set inside H and Jaccard with H, and their KCs' types."""
    rows = []
    wc, wf = t['w_counted'].sum(), t['w_family'].sum()
    h = t['in_H']
    for s in ('in_H', 'in_H90', 'in_X', 'in_N', 'in_E14'):
        m = t[s]
        rows.append(dict(wiring=t['wiring'].iloc[0], set=s[3:], n=int(m.sum()), share_kcs=float(m.mean()),
                         share_w_counted=float(t.loc[m, 'w_counted'].sum() / wc),
                         share_w_family=float(t.loc[m, 'w_family'].sum() / wf), b_mean=float(t.loc[m, 'b'].mean()),
                         b_median=float(t.loc[m, 'b'].median()), in_H=float((m & h).sum() / max(m.sum(), 1)),
                         jaccard_H=float((m & h).sum() / max((m | h).sum(), 1)),
                         **{f'type_{k}': float((t.loc[m, 'kc_type'] == k).mean()) for k in ('ab', "a'b'", 'g')},
                         claws_mean=float(t.loc[m, 'n_claws'].mean()), e14_claws_mean=float(t.loc[m, 'e14_claws'].mean()),
                         silent_on_megamat=float((t.loc[m, 'n_megamat_on'] == 0).mean())))
    return pd.DataFrame(rows)


def feature_groups(t: pd.DataFrame, claws: pd.DataFrame) -> Dict[str, np.ndarray]:
    """The feature groups that `identify` tries, as matrices over the table's KCs (labels one-hot, NaN as a level or
    the median)."""
    def onehot(cols):
        return pd.get_dummies(t[list(cols)].astype(str), dtype=float).to_numpy()

    def num(cols):
        x = t[list(cols)].astype(float)
        return x.fillna(x.median()).to_numpy()
    type_claws = np.hstack([onehot(['kc_subtype']), num(['n_claws'])])
    labels = np.hstack([type_claws, onehot(['lineage', 'zone_radial', 'zone_sector']), num(['x', 'y', 'z', 'r'])])
    syn = num(['w_counted', 'kcapl_counted', 'apl_to_kc_calyx', 'apl_to_kc_peduncle', 'apl_to_kc_lobes',
               'apl_to_kc_all', 'kc_to_apl_calyx', 'kc_to_apl_peduncle', 'kc_to_apl_lobes', 'kc_to_apl_all'])
    gl = np.hstack([claws.reindex(t.index).fillna(0).to_numpy(dtype=float), num(['n_claws'])])
    drive = num(['drive_apl16', 'threshold', 'n_claws'])
    return {'KC subtype and claws': type_claws, 'all labels (subtype, claws, lineage, zone, place)': labels,
            'APL<->KC synapses': syn, 'labels and APL<->KC synapses': np.hstack([labels, syn]),
            "the claws' glomeruli": gl, 'the evoked drive and threshold': drive,
            'everything': np.hstack([labels, syn, gl, drive])}


def identify(t: pd.DataFrame, claws: pd.DataFrame) -> pd.DataFrame:
    """Cross-validated AUC of H and of H90, and R^2 of log(1 + b), from each feature group (`feature_groups`,
    `cv_scores`)."""
    rows = []
    for name, X in feature_groups(t, claws).items():
        auc, r2 = cv_scores(X, t['in_H'].to_numpy(), np.log1p(t['b']).to_numpy())
        auc90, _ = cv_scores(X, t['in_H90'].to_numpy(), np.log1p(t['b']).to_numpy())
        rows.append(dict(wiring=t['wiring'].iloc[0], group=name, auc_H=auc, auc_H90=auc90, r2_log_b=r2,
                         n_features=int(X.shape[1])))
    return pd.DataFrame(rows)


def glomeruli(t: pd.DataFrame, claws: pd.DataFrame, orn_mean: pd.Series) -> pd.DataFrame:
    """Per glomerulus: its claws, the mean weight factor of its claws' KCs over that of all claws, the share of its
    claws on H's KCs over H's share of all claws, and its mean ORN response over the APL16 odors."""
    c = claws.reindex(t.index).fillna(0)
    f = t['factor'].to_numpy()
    n = c.sum(axis=0)
    mean_f = (c.T.to_numpy() @ f) / n.to_numpy()
    all_f = float((c.to_numpy().sum(axis=1) * f).sum() / c.to_numpy().sum())
    h = t['in_H'].to_numpy(dtype=float)
    h_share = (c.T.to_numpy() @ h) / n.to_numpy()
    h_all = float((c.to_numpy().sum(axis=1) * h).sum() / c.to_numpy().sum())
    out = pd.DataFrame({'wiring': t['wiring'].iloc[0], 'glomerulus': c.columns, 'n_claws': n.to_numpy(),
                        'factor_ratio': mean_f / all_f, 'H_ratio': h_share / h_all})
    out['orn_mean'] = out['glomerulus'].map(orn_mean)
    out['e14'] = out['glomerulus'].isin(E14_GLOMERULI)
    return out


def panel_tables(t: pd.DataFrame) -> pd.DataFrame:
    """Per panel on one wiring: the Spearman correlation of b with the base's APL-off spikes on the panel's stimuli
    (all, and without the APL16 odors), H's share of those spikes, and per b class the mean number of the panel's
    odors per KC in the family's run with APL off and on and the share silent with APL on."""
    rows = []
    cls = b_class(t['b'], t['in_H'], t['in_H90'])
    for key, spec in PANELS.items():
        base = dict(wiring=t['wiring'].iloc[0], panel=key)
        if spec['session'] is not None:
            for which in ('all', 'new'):
                x = t[f'base_off_{key}_{which}']
                r = numeric_test(x, t['b'], None, n_perm=0)
                base[f'rho_b_base_off_{which}'] = r['value']
                base[f'H_share_base_off_{which}'] = float(x[t['in_H']].sum() / max(x.sum(), 1e-300))
        base['rho_b_family_off'] = numeric_test(t[f'n_{key}_off'], t['b'], None, n_perm=0)['value']
        base['rho_b_family_on'] = numeric_test(t[f'n_{key}_on'], t['b'], None, n_perm=0)['value']
        for c in B_CLASSES:
            m = cls == c
            rows.append(dict(base, b_class=c, n=int(m.sum()), share_kcs=float(m.mean()),
                             odors_off=float(t.loc[m, f'n_{key}_off'].mean()),
                             odors_on=float(t.loc[m, f'n_{key}_on'].mean()),
                             silent_on=float((t.loc[m, f'n_{key}_on'] == 0).mean()),
                             share_responses_off=float(t.loc[m, f'n_{key}_off'].sum() / max(t[f'n_{key}_off'].sum(), 1)),
                             share_responses_on=float(t.loc[m, f'n_{key}_on'].sum() / max(t[f'n_{key}_on'].sum(), 1))))
    return pd.DataFrame(rows)


def reading_hists(wiring: str) -> pd.DataFrame:
    """The family's odors-per-KC distribution at each panel's readings (E160's reading of record and raw counts)."""
    C = _e160()
    rows = []
    for key, spec in PANELS.items():
        run = family_run(spec['input'], wiring)
        for cond, reading in spec['readings'].items():
            od = C.reading_odors(reading)
            pop = C.model_population(run, reading, wiring)
            k_rec = pop.responds[od].sum(axis=1).to_numpy()
            raw = C.read_reading(run, reading, wiring, C.SECOND_READING).values[od]
            k_raw = (raw.to_numpy(dtype=float) >= SPIKES).sum(axis=1)
            for reading_name, k in (('record', k_rec), ('raw', k_raw)):
                hst = odors_hist(k, len(od))
                rows += [dict(wiring=wiring, panel=key, condition=cond, reading=reading_name, n_odors=i, share=v,
                              n_panel_odors=len(od)) for i, v in enumerate(hst)]
    return pd.DataFrame(rows)


def flies_hists() -> pd.DataFrame:
    """The flies' odors-per-unit distributions at each panel's readings (each fly's units at the criterion of record;
    units missing an odor counted over the odors they were given)."""
    C = _e160()
    rows = []
    for key, spec in PANELS.items():
        for cond, reading in spec['readings'].items():
            od = C.reading_odors(reading)
            crit = C.criterion_of(reading)
            for fly, vals in C.flies_of(reading).items():
                r = C.responses(vals[od], crit)
                k = r.sum(axis=1, min_count=1).to_numpy(dtype=float)
                hst = odors_hist(k, len(od))
                rows += [dict(panel=key, condition=cond, fly=fly, n_odors=i, share=v, n_units=int(np.isfinite(k).sum()),
                              n_panel_odors=len(od), criterion=crit) for i, v in enumerate(hst)]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# figures

def _style(ax):
    ax.grid(True, color='#e6e6e6', lw=0.6)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


def b_bins(b: pd.Series) -> pd.Series:
    """The share of KCs in each of B_EDGES' bins."""
    e = list(B_EDGES) + [np.inf]
    lab = [_bin_label(lo, hi) for lo, hi in zip(e[:-1], e[1:])]
    c = pd.cut(b, bins=[x - 0.5 for x in e], labels=lab, right=True)
    return c.value_counts(normalize=True).reindex(lab)


def _bin_label(lo, hi) -> str:
    if hi == np.inf:
        return f'{lo}+'
    return f'{lo}' if hi - lo == 1 else f'{lo}-{hi - 1}'


def _short(v: float) -> str:
    """A weight factor for a tick label: two significant digits below 10, whole numbers above."""
    return f'{v:.2g}' if v < 10 else f'{v:.0f}'


def fig_metric(tabs: Mapping[str, pd.DataFrame], out: Path) -> None:
    """The metric on the APL16 panel: b's distribution with each bin's weight factor, the APL->KC weight's cumulative
    share by KC (counted and the family's), and the factor against the number of APL16 odors."""
    import matplotlib.pyplot as plt
    real = tabs['real']
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw=dict(width_ratios=[1.4, 1, 1]))
    ax = axs[0]
    sh = b_bins(real['b'])
    x = np.arange(len(sh))
    ax.bar(x, sh.to_numpy(), width=0.75, color=BLUE, label='hemibrain wiring')
    for i, w in enumerate(REDRAWN):
        ax.plot(x, b_bins(tabs[w]['b']).to_numpy(), 'o', ms=3.5, color=GREY, alpha=0.8,
                label='the seven re-drawn wirings' if i == 0 else None)
    mb = (real['b'] + 1).mean()
    e = list(B_EDGES) + [real['b'].max() + 1]
    labs = []
    for lo, hi, lab in zip(e[:-1], e[1:], sh.index):
        f_lo, f_hi = ((lo + 1) / mb) ** EXPONENT, (hi / mb) ** EXPONENT
        labs.append(f'{lab}\n{_short(f_lo)}' + ('' if hi - lo == 1 else f'-{_short(f_hi)}'))
    ax.set_xticks(x, labs, fontsize=7.5)
    ax.set(xlabel='b: summed spikes over the 16 APL16 odors, APL off (base)\n'
                  '(second line: the weight factor it gives, hemibrain)',
           ylabel='fraction of KCs', title='The breadth b behind the APL weights')
    ax.legend(frameon=False, fontsize=8)
    _style(ax)
    ax = axs[1]
    for i, w in enumerate(REDRAWN):
        fx, fy = lorenz(tabs[w]['w_family'])
        ax.plot(fx, fy, color=LIGHT_BLUE, lw=1, label='the family, re-drawn wirings' if i == 0 else None)
    fx, fy = lorenz(real['w_counted'])
    ax.plot(fx, fy, color=GREY, lw=2, label='counted synapses alone (exponent 0)')
    fx, fy = lorenz(real['w_family'])
    ax.plot(fx, fy, color=BLUE, lw=2, label='the family (exponent 2), hemibrain')
    nh = int(real['in_H'].sum())
    ax.plot([nh / len(real)], [0.5], 'o', color=VIOLET, ms=7, label=f'H: {nh} KCs ({nh / len(real):.1%}) hold half')
    ax.set(xlabel='fraction of KCs, by APL->KC weight (largest first)', ylabel="cumulative share of APL->KC weight",
           title="Where APL's weight onto KCs goes", xlim=(0, 1), ylim=(0, 1.01))
    ax.legend(frameon=False, fontsize=8, loc='lower right')
    _style(ax)
    ax = axs[2]
    rng = np.random.default_rng(0)
    k = real['n_odors_apl16_base_off'].to_numpy(dtype=float)
    ax.scatter(k + rng.uniform(-0.3, 0.3, len(k)), real['factor'], s=5, color=BLUE, alpha=0.35, lw=0)
    med = real.groupby('n_odors_apl16_base_off')['factor'].median()
    ax.plot(med.index, med.to_numpy(), '-', color=VIOLET, lw=2, label='median')
    ax.set_yscale('log')
    ax.set(xlabel='APL16 odors with 2 or more spikes, APL off (base)', ylabel='weight factor ((b+1)/mean)^2',
           title='The factor against the number of odors (hemibrain)')
    ax.legend(frameon=False, fontsize=8)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def fig_panel(key: str, hist: pd.DataFrame, fhist: pd.DataFrame, ptab: pd.DataFrame, out: Path) -> None:
    """One panel: the odors-per-KC distribution of the family (reading of record) against the flies, per condition the
    flies have, and the same KCs' number of the panel's odors by their class on the APL16 panel."""
    import matplotlib.pyplot as plt
    spec = PANELS[key]
    conds = list(spec['readings'])
    fig, axs = plt.subplots(1, len(conds) + 1, figsize=(5.2 * (len(conds) + 1), 4.4))
    for ax, cond in zip(axs, conds):
        h = hist[(hist.panel == key) & (hist.condition == cond) & (hist.reading == 'record')]
        n = int(h['n_panel_odors'].iloc[0])
        piv = h.pivot(index='n_odors', columns='wiring', values='share')
        x = piv.index.to_numpy()
        fly_col = VIOLET if cond == 'on' else MAGENTA
        fh = fhist[(fhist.panel == key) & (fhist.condition == cond)].pivot(index='n_odors', columns='fly',
                                                                            values='share')
        for i, f in enumerate(fh.columns):
            ax.plot(fh.index, fh[f].where(fh[f] > 0), '-', color=fly_col, lw=0.7, alpha=0.45,
                    label='each fly' if i == 0 else None)
        ax.plot(fh.index, fh.mean(axis=1).where(fh.mean(axis=1) > 0), '-', color=fly_col, lw=2.2,
                label=f"{spec['flies'][cond]}, mean")
        lo, hi = piv[list(REDRAWN)].min(axis=1), piv[list(REDRAWN)].max(axis=1)
        ax.fill_between(x, lo.where(hi > 0), hi.where(hi > 0), color=LIGHT_BLUE, alpha=0.6, lw=0,
                        label='model, re-drawn wirings (range)')
        ax.plot(x, piv['real'].where(piv['real'] > 0), 'o-', color=BLUE, lw=2, ms=4,
                label=f"model, APL {cond}, hemibrain")
        ax.set_yscale('log')
        lab = spec['label'][0].upper() + spec['label'][1:]
        ax.set(xlabel=f"odors per KC (of {n})", ylabel='fraction of KCs', title=f"{lab}: odors per KC, APL {cond}")
        ax.set_xlim(-0.5, min(n, 12) + 0.5)
        ax.legend(frameon=False, fontsize=7.5)
        _style(ax)
    ax = axs[-1]
    p = ptab[ptab.panel == key]
    xs = np.arange(len(B_CLASSES))
    for j, (col, colr, lab) in enumerate((('odors_off', AQUA, 'APL off'), ('odors_on', BLUE, 'APL on'))):
        piv = p.pivot(index='b_class', columns='wiring', values=col).reindex(list(B_CLASSES))
        v = piv['real'].to_numpy()
        lo, hi = piv.min(axis=1).to_numpy(), piv.max(axis=1).to_numpy()
        ax.bar(xs + (j - 0.5) * 0.38, v, width=0.36, color=colr, label=f'{lab} (hemibrain; bar: all eight wirings)')
        ax.errorbar(xs + (j - 0.5) * 0.38, v, yerr=[v - lo, hi - v], fmt='none', ecolor='#333333', lw=1, capsize=2)
    n_cls = p[p.wiring == 'real'].set_index('b_class').reindex(list(B_CLASSES))['share_kcs']
    ax.set_xticks(xs, [f'{c}\n({s:.0%} of KCs)' for c, s in zip(B_CLASSES, n_cls)], fontsize=8)
    n_od = len(_e160().reading_odors(spec['readings']['on']))
    ax.set(ylabel=f"mean odors per KC on {spec['label']} (of {n_od}),\nthe family's run, 2 or more spikes",
           title=f"The same KCs on {spec['label']}, by their b")
    ax.legend(frameon=False, fontsize=8)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def fig_correlates(cor: pd.DataFrame, out: Path) -> None:
    """Each feature's statistic on the hemibrain wiring (dot), the re-drawn wirings' range (bar) and the null."""
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(14, 6.2), gridspec_kw=dict(width_ratios=[1, 1.25]))
    for ax, kind in zip(axs, ('categorical', 'numeric')):
        c = cor[cor.kind == kind]
        feats = list(dict.fromkeys(c.feature))
        real = c[c.wiring == 'real'].set_index('feature').reindex(feats)
        red = c[c.wiring != 'real'].groupby('feature')['value'].agg(['min', 'max']).reindex(feats)
        y = np.arange(len(feats))[::-1]
        ax.hlines(y, red['min'], red['max'], color=LIGHT_BLUE, lw=5, label='re-drawn wirings (range)')
        cols = [BLUE if real.loc[f, 'side'] == 'input' else VIOLET for f in feats]
        ax.scatter(real['value'], y, color=cols, s=40, zorder=3)
        if kind == 'categorical':
            ax.scatter(real['null_p95'], y, marker='|', s=160, color='#333333', zorder=4,
                       label="permutations' 95th percentile")
            wp = real['null_within_p95']
            ax.scatter(wp, y, marker='x', s=40, color='#333333', zorder=4, label='the same within KC type')
            ax.set(xlabel='share of the variance of log(1 + b)', title='Labels: share of the variance of log(1 + b)')
        else:
            ax.hlines(y, real['null_lo'], real['null_hi'], color='#333333', lw=1.2, zorder=4,
                      label='null: permuted within type and claw number (95 %)')
            ax.axvline(0, color='#999999', lw=0.8)
            ax.set(xlabel='Spearman correlation with b', title='Numeric features: Spearman correlation with b')
        ax.set_yticks(y, [real.loc[f, 'label'] for f in feats], fontsize=8.5)
        ax.scatter([], [], color=BLUE, s=40, label="hemibrain, the KC's input (enters b)")
        ax.scatter([], [], color=VIOLET, s=40, label='hemibrain, a label of the cell (does not)')
        ax.legend(frameon=False, fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=2)
        _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches='tight')
    plt.close(fig)


def fig_glomeruli(gl: pd.DataFrame, out: Path, top: int = 22) -> None:
    """The glomeruli whose claws' KCs the breadth weighting favours most (hemibrain), with the re-drawn wirings."""
    import matplotlib.pyplot as plt
    real = gl[gl.wiring == 'real'].set_index('glomerulus')
    red = gl[gl.wiring != 'real'].groupby('glomerulus')['factor_ratio'].agg(['min', 'max'])
    order = real[real.n_claws >= 20].sort_values('factor_ratio', ascending=False).index[:top]
    fig, ax = plt.subplots(figsize=(13, 4.6))
    x = np.arange(len(order))
    cols = [VIOLET if real.loc[g, 'e14'] else BLUE for g in order]
    ax.bar(x, real.loc[order, 'factor_ratio'], color=cols, width=0.7)
    r = red.reindex(order)
    ax.vlines(x, r['min'], r['max'], color='#333333', lw=1.5, label='re-drawn wirings (range)')
    ax.axhline(1, color='#999999', lw=0.8)
    ax.set_xticks(x, [f"{g}\n{real.loc[g, 'orn_mean']:.0f}" if np.isfinite(real.loc[g, 'orn_mean']) else f'{g}\n-'
                      for g in order], fontsize=8)
    from matplotlib.patches import Patch
    ax.add_artist(ax.legend(handles=[Patch(color=VIOLET, label="one of E14's eight shared-drive glomeruli"),
                                     Patch(color=BLUE, label='other glomeruli')],
                            frameon=False, fontsize=8, loc='upper center'))
    ax.set(ylabel="mean weight factor of its claws' KCs\nover that of all claws",
           xlabel='glomerulus (20 or more claws), and its mean ORN response over the APL16 odors (spikes/s)',
           title='Which glomeruli feed the KCs that the breadth weighting loads (hemibrain wiring)')
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def fig_identify(idf: pd.DataFrame, out: Path) -> None:
    """Cross-validated AUC of H by feature group: hemibrain and the re-drawn wirings' range."""
    import matplotlib.pyplot as plt
    groups = list(dict.fromkeys(idf.group))
    real = idf[idf.wiring == 'real'].set_index('group').reindex(groups)
    fig, ax = plt.subplots(figsize=(9.5, 4.6))
    y = np.arange(len(groups))[::-1] * 1.0
    for col, dy, colr, lab in (('auc_H', 0.15, BLUE, "H (half of APL's weight)"),
                               ('auc_H90', -0.15, VIOLET, 'H90 (90 % of it)')):
        red = idf[idf.wiring != 'real'].groupby('group')[col].agg(['min', 'max']).reindex(groups)
        ax.hlines(y + dy, red['min'], red['max'], color=colr, alpha=0.3, lw=5)
        ax.scatter(real[col], y + dy, color=colr, s=40, zorder=3, label=f'{lab}: hemibrain (dot), re-drawn (bar)')
    ax.axvline(0.5, color='#999999', lw=0.8)
    ax.set_yticks(y, groups, fontsize=9)
    ax.set(xlim=(0.4, 1.0), xlabel='cross-validated AUC (0.5: chance, 1: perfect)',
           title="How well each kind of information picks out the KCs that hold APL's weight")
    ax.legend(frameon=False, fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches='tight')
    plt.close(fig)


# ---------------------------------------------------------------------------

def out_dir() -> Path:
    d = H.shared_dir() / 'results' / NAME
    d.mkdir(parents=True, exist_ok=True)
    return d


def _json_default(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return str(x)


def summarize(tabs: Mapping[str, pd.DataFrame], cor: pd.DataFrame, ov: pd.DataFrame, idf: pd.DataFrame,
              gl: pd.DataFrame, ptab: pd.DataFrame) -> dict:
    """The headline numbers the note quotes (hemibrain, with the re-drawn wirings' range)."""
    def rng(vals):
        v = np.asarray(list(vals), dtype=float)
        return dict(min=float(v.min()), max=float(v.max()))
    s = {}
    for w, t in tabs.items():
        s.setdefault('metric', {})[w] = dict(
            b_mean=float(t['b'].mean()), b_median=float(t['b'].median()), b_zero=float((t['b'] == 0).mean()),
            b_max=float(t['b'].max()), b_p90=float(t['b'].quantile(0.9)), factor_min=float(t['factor'].min()),
            factor_max=float(t['factor'].max()), factor_median=float(t['factor'].median()),
            gini_counted=gini(t['w_counted']), gini_family=gini(t['w_family']), n_H=int(t['in_H'].sum()),
            share_H=float(t['in_H'].mean()),
            rho_b_n_odors=numeric_test(t['n_odors_apl16_base_off'], t['b'], None, n_perm=0)['value'],
            rho_b_family_apl16_off=numeric_test(t['n_apl16_off'], t['b'], None, n_perm=0)['value'])
    s['metric_redrawn_range'] = {k: rng(s['metric'][w][k] for w in REDRAWN) for k in s['metric']['real']}
    return s


def main() -> dict:
    t0 = time.time()
    out = out_dir()
    if not np.isclose(_e161().FAMILY_EXP, EXPONENT):
        raise RuntimeError(f"E161's family exponent {_e161().FAMILY_EXP} is not {EXPONENT}")
    labels, lrec = labels_table()
    orn_mean = glomerulus_orn_strength()
    lock171 = H.HERE / 'experiments' / 'E171_lock.json'
    sets171 = json.loads(lock171.read_text())['sets']
    tabs, claws, recs = {}, {}, {}
    cors, ovs, ids, gls, pts, hists = [], [], [], [], [], []
    for w in WIRINGS:
        t, c, rec = kc_table(w, labels, orn_mean, sets171)
        tabs[w], claws[w], recs[w] = t, c, rec
        cors.append(correlates(t))
        ovs.append(overlaps(t))
        ids.append(identify(t, c))
        gls.append(glomeruli(t, c, orn_mean))
        pts.append(panel_tables(t))
        hists.append(reading_hists(w))
        print(f'{w}: {time.time() - t0:.0f} s', flush=True)
    kc = pd.concat(tabs.values()).reset_index()
    cor, ov, idf = pd.concat(cors, ignore_index=True), pd.concat(ovs, ignore_index=True), pd.concat(ids, ignore_index=True)
    gl, ptab, hist = pd.concat(gls, ignore_index=True), pd.concat(pts, ignore_index=True), pd.concat(hists, ignore_index=True)
    fh = flies_hists()
    summ = summarize(tabs, cor, ov, idf, gl, ptab)
    metric = pd.DataFrame([dict(wiring=w, **v) for w, v in summ['metric'].items()])
    kc.to_parquet(out / 'kc_table.parquet')
    for name, df in (('metric', metric), ('correlates', cor), ('overlaps', ov), ('identify', idf),
                     ('glomeruli', gl), ('panels', ptab), ('panel_hist', hist), ('flies_hist', fh)):
        df.to_csv(out / f'{name}.csv', index=False)
    (out / 'summary.json').write_text(json.dumps(summ, indent=1, default=_json_default) + '\n')
    fig_metric(tabs, out / 'fig_apl16_metric.png')
    for key in PANELS:
        fig_panel(key, hist, fh, ptab, out / f'fig_panel_{key}.png')
    fig_correlates(cor, out / 'fig_correlates.png')
    fig_glomeruli(gl, out / 'fig_glomeruli.png')
    fig_identify(idf, out / 'fig_identify.png')
    files = {w: dict(onhand=dict(path=str(onhand_path(w)), sha256=_sha256_file(onhand_path(w))),
                     factors=dict(path=str(factors_path(w)), sha256=_sha256_file(factors_path(w)))) for w in WIRINGS}
    prov = dict(script=SCRIPT, request="Tom's request of 2026-12-14 in hal's terminal (the breadth metric's report)",
                host=socket.gethostname(), time=datetime.now().strftime('%Y-%m-%d %H:%M'),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(), exponent=EXPONENT, spikes=SPIKES,
                n_perm=N_PERM, seed=SEED, n_folds=N_FOLDS, e14_glomeruli=list(E14_GLOMERULI), apl16=list(APL16),
                runs=recs, files=files, labels=lrec,
                e171_lock=dict(path=str(lock171), sha256=_sha256_file(lock171)),
                orn_input_sha256=hashlib.sha256(pd.util.hash_pandas_object(H.apl16_orn_deltas()).to_numpy().tobytes()
                                                ).hexdigest(),
                simulations='none: saved runs and tables only')
    (out / 'provenance.json').write_text(json.dumps(prov, indent=1, default=_json_default) + '\n')
    print(f'done in {time.time() - t0:.0f} s: {out}', flush=True)
    return summ


if __name__ == '__main__':
    main()

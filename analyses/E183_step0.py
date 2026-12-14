#!/usr/bin/env python3
"""E183's step 0 (the per-glomerulus gains to and from APL screened at fixed profiles): who a glomerulus weighting can
pick, from saved runs and the wirings' tables only (no simulation), and the profile files the screen's runner reads
(experiments/E183_glomerulus_apl_screen.py). The spec: the shared directory's notes/new_directions_2026-12-14.md, entry
E183 (design items 1 to 3), its first addendum (B, step 0's inputs) and its second addendum (sets E, Cv, D, X8; table
A's clean panels).

Fitted on S's wirings (real, P1, P2, M1) and read on T's (P3, P4, M2, M3).

Targets, per wiring:
- H: the breadth weighting's own top KCs, the fewest holding half of the family's APL->KC weight (counted weight times
  ((b + 1) / mean(b + 1)) ** 2; analyses/kc_breadth_weighting_report.py's `half_weight_set`), an identity;
- N: the family's megamat co-responders, E171's set N (4 or more megamat odors with APL on; experiments/E171_lock.json,
  base F);
- NK: the same set of K0, the family without its breadth weighting (E171's base K, E161's K0 read);
- V: validation2's co-responders, E171's set V (N's rule on the family's validation2 run; not cut: under twice N).

Features, per KC (`feature_sets`):
- its claws per glomerulus (counts; the run's claw metadata, kc_of_claw and claw_glomerulus);
- b, its APL-off spike count over the APL16 input in the family's base (E161's pass over the odors on hand, whose APL16
  columns give the family's breadth exactly); b over validation2's four APL16 odors only (b without megamat's odors);
  b over the stimuli on hand that megamat's read leaves out (E161's `kept_stimuli` rule);
- its lead glomerulus: the glomerulus of its claw with the largest evoked drive (window minus settled pre-odor mean,
  clipped at 0, summed over the run's odors) with APL off, in the family's megamat run and in its validation2 run;
- its KC type and claw number;
- two pair scores, each the mean over pairs of its claws (a pair from one glomerulus counts 1): the co-activity of
  their glomeruli (Pearson correlation of the ORN input over the stimuli on hand that megamat's read leaves out), and the
  overlap of their glomeruli's bouton territories over the hemibrain's APL arbor units (cosine similarity of each
  glomerulus's share of its boutons' APL<->PN synapses in each unit, both directions, calyx only; Pratyush's tables,
  read as pyolfsysm reads them for the local APL, E162). The territories are taken per glomerulus, not per bouton: the
  saved runs do not name their boutons' hemibrain IDs.
Not computed: the claws per glomerulus summed by PN->claw weight (the claw x bouton weights come from E83's
`wiring_parts`, which runs the base).

The model: an L2 logistic regression on standardized features with balanced classes, C chosen by leave-one-wiring-out
AUC within S (`fit_logistic`), refitted on all of S and read on each of T's wirings.

Tables (the shared directory's results/E183_glomerulus_apl_screen/step0/): auc.csv (AUC on T, target x feature set);
shares.csv (the share of the target's co-responses, or for H of the family's APL->KC weight, that the model's top KCs
hold at the target's size, beside the set's own share, the best possible and chance); cross_read.csv (each target's
model read on every target: megamat's weighting on validation2's set and the reverse); set_scores.csv (one-feature
scores read on each target without fitting: E14's eight's claw count (set E), D's, X8's, the profiles C, Cv and B as a
KC's summed log-factor, b), with the clean panels of the second addendum's table A beside; lead_glomeruli.csv (per
panel, each glomerulus's share of the KCs it leads and of the co-responses they hold); clean_panels.csv;
kc_table.parquet; summary.json; provenance.json.

Profiles (results/E183_glomerulus_apl_screen/profiles/<name>.csv, columns glomerulus,score, one row per glomerulus of
the wirings, 0 where unscored; site-agnostic, the runner applies a site and a dose): C, Cv, B, P, E, D_megamat,
D_validation2, X8_1, X8_2, and profiles.json describing them. A score is a log-factor per claw (E75's
`profile_factors`: at a claw or bouton exp(score), at the KC forms exp(the sum over its claws)):
- C: per glomerulus, ln(its led KCs' share of the family's megamat co-responses / their share of the KCs with a lead)
  over S's four wirings pooled, clipped at +-ln 4 (no fly value enters);
- Cv: C's rule on the family's validation2 run and validation2's leads;
- B: the ridge coefficients of 2 ln((b + 1) / mean(b + 1)) (the log of the family's breadth factor, mean within each
  wiring) on a KC's claws per glomerulus, over S's KCs, penalty by leave-one-wiring-out R^2 within S (unscaled);
- P: C permuted among the driven glomeruli (the lab input's glomeruli with MIN_CLAWS or more claws on the hemibrain
  wiring), one draw, seed P_SEED;
- E: E14's eight shared-drive glomeruli (E75's E15_EIGHT) at 1, the rest 0;
- D_<panel>: the eight driven glomeruli with the largest mean ORN response over the stimuli on hand that the panel's
  read leaves out, at 1;
- X8_1, X8_2: eight driven glomeruli outside E drawn at random (seeds X8_SEEDS) with summed claws on the hemibrain
  wiring within X8_TOL of E's, at 1.
- R: per glomerulus, the correlation over megamat's odors between the family's signed soma strength error (S's mean
  strength by odor at the KC somata, read as E136's loss reads it, minus the mean of megamat's fit half's flies) and
  the glomerulus's share of each odor's bouton rate change (APL on, S's mean), z-scored over the glomeruli
  (`--part r` writes it alone beside a whole run's profiles).

Usage (from the repository root; about 10 to 20 min the first time, the per-wiring tables cached in
outputs/E183_glomerulus_apl_screen/step0_cache/):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m analyses.E183_step0 [--fresh]
"""
from __future__ import annotations

import argparse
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

EXPERIMENT = 'E183_glomerulus_apl_screen'
SCRIPT = 'analyses/E183_step0.py'
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
# E14's eight glomeruli with the most drive shared by the fruity and the small esters (E75's E15_EIGHT), set E
E_EIGHT: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
CLIP = float(np.log(4.0))
MIN_CLAWS = 20                      # a driven glomerulus: ORN data and 20 or more claws (E184's free gains)
P_SEED = 183
X8_SEEDS: Dict[str, int] = {'X8_1': 18301, 'X8_2': 18302}
X8_TOL = 0.05
N_SET = 8
C_GRID: Tuple[float, ...] = tuple(float(x) for x in np.logspace(-3, 1, 7))
ALPHA_GRID: Tuple[float, ...] = tuple(float(x) for x in np.logspace(-2, 4, 13))
SEED = 0
CACHE_VERSION = 1
TARGETS: Dict[str, str] = {
    'H': "the breadth weighting's top KCs (the fewest holding half of the family's APL->KC weight)",
    'N': "the family's megamat co-responders (E171's N: 4 or more megamat odors, APL on)",
    'NK': "K0's megamat co-responders (E171's N of base K, the family without its breadth weighting)",
    'V': "validation2's co-responders (E171's V: 4 or more validation2 odors, APL on, the family)",
}
# the values whose share the top KCs hold, per target (column of the KC table)
TARGET_VALUES: Dict[str, str] = {'H': 'w_family', 'N': 'co_F_megamat', 'NK': 'co_K_megamat', 'V': 'co_F_validation2'}
# the panel each target is read on, for table A's clean panels
TARGET_PANEL: Dict[str, str] = {'H': 'apl16', 'N': 'megamat', 'NK': 'megamat', 'V': 'validation2'}
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'apl16')
# the second addendum's table A (sets and profiles by the panels that hold an odor they were chosen on), per set as
# written here: D_<panel> is the rule's set for its own read panel
CLEAN: Dict[str, Dict[str, str]] = {
    'E': dict(megamat='not clean (holds all six ester odors)', validation2='clean', apl16='where chosen'),
    'C': dict(megamat='where chosen', validation2='clean', apl16='not clean (12 shared odors)'),
    'Cv': dict(megamat='clean', validation2='where chosen', apl16='not clean (shares 4 odors)'),
    'D_megamat': dict(megamat='clean', validation2="not clean (chosen on validation2's other odors)",
                      apl16="not clean (chosen on its four validation2 odors)"),
    'D_validation2': dict(megamat="not clean (chosen on megamat's other odors)", validation2='clean',
                          apl16="not clean (chosen on its twelve megamat odors)"),
    'X8_1': dict(megamat='control', validation2='control', apl16='control'),
    'X8_2': dict(megamat='control', validation2='control', apl16='control'),
    'B': dict(megamat='not clean (b holds 12 megamat odors)', validation2='not clean (b holds 4 validation2 odors)',
              apl16='where chosen'),
    'P': dict(megamat='control', validation2='control', apl16='control'),
    'R': dict(megamat="where chosen (the fit half's flies; T against the held-out half tests flies)",
              validation2='clean', apl16='not clean (12 shared odors)'),
}
R_HALF = 'fit'                      # megamat's fit half, the spec's half a
R_PART = 'strength/rate'
PN_APL_TABLES: Dict[str, Tuple[str, str, str, Tuple[str, str, str]]] = {
    # direction: (file, PN type column, PN body column, the APL side's coordinates)
    'APL>PN': ('APLunit-to-PNbouton_Connectivity_2025-12-05-13-39-22.parquet', 'type_post', 'bodyId_post',
               ('x_pre', 'y_pre', 'z_pre')),
    'PN>APL': ('PNbouton-to-APLunit_Connectivity_2025-12-05-13-39-22.parquet', 'type_pre', 'bodyId_pre',
               ('x_post', 'y_post', 'z_post')),
}


# ---------------------------------------------------------------------------
# pure functions (tested in test/test_e183_step0.py)

def claws_per_glomerulus(kc_of_claw: Sequence, claw_glomerulus: Sequence, kcs: Optional[Sequence] = None,
                         glomeruli: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """KCs x glomeruli: each KC's number of claws from each glomerulus (rows `kcs`, columns `glomeruli`, 0 where none;
    by default those of the claws, sorted)."""
    df = pd.DataFrame({'kc_id': np.asarray(kc_of_claw), 'glomerulus': np.asarray(claw_glomerulus).astype(str)})
    c = df.groupby(['kc_id', 'glomerulus']).size().unstack(fill_value=0)
    if kcs is not None:
        c = c.reindex(list(kcs), fill_value=0)
    if glomeruli is not None:
        c = c.reindex(columns=list(glomeruli), fill_value=0)
    c.index.name, c.columns.name = 'kc_id', 'glomerulus'
    return c.astype(float)


def lead_glomerulus(kc_of_claw: Sequence, claw_glomerulus: Sequence, drive: Sequence[float]) -> pd.Series:
    """Per KC, the glomerulus of its claw with the largest `drive` (the first such claw on a tie); NaN where none of its
    claws has a drive above 0."""
    df = pd.DataFrame({'kc_id': np.asarray(kc_of_claw), 'glomerulus': np.asarray(claw_glomerulus).astype(str),
                       'd': np.asarray(drive, dtype=float)})
    g = df.groupby('kc_id', sort=True)['d']
    lead = pd.Series(df['glomerulus'].to_numpy()[g.idxmax().to_numpy()], index=g.max().index, dtype=object)
    lead[(g.max() <= 0).to_numpy()] = np.nan
    lead.index.name = 'kc_id'
    return lead.rename('lead')


def pair_score(kc_of_claw: Sequence, claw_glomerulus: Sequence, sim: pd.DataFrame) -> pd.Series:
    """Per KC, the mean of `sim` (glomeruli x glomeruli) over the pairs of its claws whose glomeruli `sim` holds
    (finite values only); NaN for a KC with no such pair."""
    pos = {str(x): i for i, x in enumerate(sim.index)}
    M = sim.to_numpy(dtype=float)
    df = pd.DataFrame({'kc_id': np.asarray(kc_of_claw),
                       'gi': [pos.get(str(x), -1) for x in np.asarray(claw_glomerulus)]})
    out = {}
    for k, sub in df.groupby('kc_id', sort=True):
        ii = sub['gi'].to_numpy()
        ii = ii[ii >= 0]
        if len(ii) < 2:
            out[k] = np.nan
            continue
        v = M[np.ix_(ii, ii)][np.triu_indices(len(ii), k=1)]
        v = v[np.isfinite(v)]
        out[k] = float(v.mean()) if len(v) else np.nan
    s = pd.Series(out, dtype=float)
    s.index.name = 'kc_id'
    return s


def coactivity(orn: pd.DataFrame) -> pd.DataFrame:
    """Glomeruli x glomeruli: the Pearson correlation of the rows of `orn` (glomeruli x stimuli) over its stimuli;
    NaN for a glomerulus without variance."""
    return orn.astype(float).T.corr()


def cosine_similarity(shares: pd.DataFrame) -> pd.DataFrame:
    """Rows x rows: the cosine similarity of the rows of `shares` (NaN for an all-zero row)."""
    X = shares.to_numpy(dtype=float)
    n = np.linalg.norm(X, axis=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        Y = X / n[:, None]
    S = Y @ Y.T
    S[n == 0, :] = np.nan
    S[:, n == 0] = np.nan
    return pd.DataFrame(S, index=shares.index, columns=shares.index)


def lead_shares(lead: pd.Series, values: pd.Series) -> pd.DataFrame:
    """Per glomerulus leading a KC: n (KCs it leads), share_kcs (of the KCs with a lead), share_values (of `values`
    summed over those KCs; `values` aligned with `lead`, e.g. co-responses) and their ratio."""
    df = pd.DataFrame({'lead': lead, 'v': values}).dropna(subset=['lead'])
    g = df.groupby('lead')
    tot = float(df['v'].sum())
    out = pd.DataFrame({'n': g.size(), 'share_kcs': g.size() / len(df),
                        'share_values': g['v'].sum() / tot if tot > 0 else np.nan})
    out['ratio'] = out['share_values'] / out['share_kcs']
    out.index.name = 'glomerulus'
    return out


def profile_c(lead: pd.Series, values: pd.Series, clip: float = CLIP) -> pd.Series:
    """C's rule: per glomerulus leading a KC, ln(its led KCs' share of `values` / their share of the KCs with a lead),
    clipped at +-`clip` (a glomerulus whose KCs hold none at -`clip`)."""
    sh = lead_shares(lead, values)
    with np.errstate(divide='ignore'):
        r = np.log(sh['ratio'].astype(float))
    return r.clip(-clip, clip).rename('score')


def permuted_profile(scores: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """`scores` (0 where a glomerulus has none) permuted among the glomeruli `driven` by numpy's default_rng(seed);
    indexed by `driven`."""
    d = list(driven)
    v = scores.reindex(d).fillna(0.0).to_numpy(dtype=float)
    p = np.random.default_rng(seed).permutation(len(v))
    return pd.Series(v[p], index=pd.Index(d, name='glomerulus'), name='score')


def matched_draw(claws: pd.Series, pool: Sequence[str], size: int, target: float, tol: float, seed: int,
                 max_tries: int = 1_000_000) -> List[str]:
    """The first draw by numpy's default_rng(seed) of `size` glomeruli of `pool` (sorted first) without replacement
    whose summed claws (`claws`, per glomerulus) lie within `tol` of `target` (relative); sorted. RuntimeError if none
    in `max_tries`."""
    p = sorted(map(str, pool))
    c = claws.reindex(p).fillna(0.0).to_numpy(dtype=float)
    rng = np.random.default_rng(seed)
    for _ in range(max_tries):
        ix = rng.choice(len(p), size, replace=False)
        if abs(c[ix].sum() - target) <= tol * target:
            return sorted(p[i] for i in ix)
    raise RuntimeError(f'no draw of {size} within {tol} of {target} claws in {max_tries} tries')


def top_by(values: pd.Series, n: int, among: Optional[Sequence[str]] = None) -> List[str]:
    """The `n` labels with the largest values (among `among`, if given; ties by label), sorted."""
    v = values if among is None else values.reindex(list(among))
    v = v.dropna()
    df = pd.DataFrame({'k': list(v.index), 'v': v.to_numpy(dtype=float)}).sort_values(['v', 'k'],
                                                                                      ascending=[False, True])
    return sorted(df['k'].iloc[:n])


def top_share(score: pd.Series, values: pd.Series, k: int, seed: int = SEED) -> float:
    """The share of `values`' total held by the `k` units with the highest `score` (aligned on `values`' index; NaN
    scores last; ties in a fixed random order, numpy's default_rng(seed))."""
    s = score.reindex(values.index).astype(float).to_numpy()
    tie = np.random.default_rng(seed).random(len(s))
    order = np.lexsort((tie, -np.where(np.isfinite(s), s, -np.inf)))
    v = values.to_numpy(dtype=float)
    tot = float(v.sum())
    return float(v[order[:int(k)]].sum() / tot) if tot > 0 else float('nan')


def auc(score: Sequence[float], target: Sequence[bool]) -> float:
    """The AUC of `score` for the binary `target` (NaN scores at the median; NaN with one class only)."""
    from sklearn.metrics import roc_auc_score
    s = np.asarray(score, dtype=float)
    t = np.asarray(target, dtype=bool)
    if t.all() or not t.any():
        return float('nan')
    if not np.isfinite(s).all():
        s = np.where(np.isfinite(s), s, np.nanmedian(s) if np.isfinite(s).any() else 0.0)
    return float(roc_auc_score(t, s))


def _logistic(C: float):
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return make_pipeline(StandardScaler(), LogisticRegression(C=float(C), max_iter=5000, class_weight='balanced'))


def fit_logistic(X: np.ndarray, y: Sequence[bool], groups: Sequence[str], Cs: Sequence[float] = C_GRID):
    """An L2 logistic regression of `y` on standardized `X` (balanced classes), C chosen from `Cs` by the mean AUC over
    leave-one-group-out folds (a tie to the smaller C), then refitted on all rows. Returns (model, C, {C: inner AUC})."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=bool)
    g = np.asarray(groups)
    inner = {}
    for C in Cs:
        aucs = []
        for grp in sorted(set(g)):
            te = g == grp
            if y[te].all() or not y[te].any() or y[~te].all() or not y[~te].any():
                continue
            m = _logistic(C).fit(X[~te], y[~te])
            aucs.append(auc(m.predict_proba(X[te])[:, 1], y[te]))
        inner[float(C)] = float(np.mean(aucs)) if aucs else float('nan')
    best = max(inner, key=lambda c: (np.nan_to_num(inner[c], nan=-1.0), -c))
    return _logistic(best).fit(X, y), best, inner


def ridge_profile(X: pd.DataFrame, y: Sequence[float], groups: Sequence[str], alphas: Sequence[float] = ALPHA_GRID
                  ) -> Tuple[pd.Series, float, float, Dict[float, float]]:
    """A ridge regression of `y` on the columns of `X` (unscaled, with an intercept), its penalty chosen from `alphas`
    by the mean R^2 over leave-one-group-out folds (a tie to the larger penalty), refitted on all rows. Returns (the
    coefficients by column, the intercept, the penalty, {penalty: inner R^2})."""
    from sklearn.linear_model import Ridge
    from sklearn.metrics import r2_score
    A = X.to_numpy(dtype=float)
    yy = np.asarray(y, dtype=float)
    g = np.asarray(groups)
    inner = {}
    for a in alphas:
        r2 = []
        for grp in sorted(set(g)):
            te = g == grp
            m = Ridge(alpha=float(a)).fit(A[~te], yy[~te])
            r2.append(r2_score(yy[te], m.predict(A[te])))
        inner[float(a)] = float(np.mean(r2))
    best = max(inner, key=lambda a: (inner[a], a))
    m = Ridge(alpha=best).fit(A, yy)
    return pd.Series(m.coef_, index=X.columns, name='score'), float(m.intercept_), best, inner


def log_breadth_factor(b: pd.Series, wiring: pd.Series, k: float = 2.0) -> pd.Series:
    """k ln((b + 1) / mean(b + 1)), the mean within each wiring (the log of the family's breadth factor)."""
    bp1 = b.astype(float) + 1.0
    return k * np.log(bp1 / bp1.groupby(wiring.to_numpy()).transform('mean'))


def kc_score(claws: pd.DataFrame, profile: pd.Series) -> pd.Series:
    """A KC's summed log-factor of a profile at the KC forms: its claws per glomerulus times the glomeruli's scores
    (0 for a glomerulus the profile lacks)."""
    p = profile.reindex(claws.columns).fillna(0.0).to_numpy(dtype=float)
    return pd.Series(claws.to_numpy(dtype=float) @ p, index=claws.index)


def profile_frame(scores: pd.Series, glomeruli: Sequence[str]) -> pd.DataFrame:
    """A profile file's table: glomerulus, score, one row per glomerulus of `glomeruli` (sorted), 0 where unscored."""
    gl = sorted(map(str, glomeruli))
    s = scores.copy()
    s.index = s.index.astype(str)
    return pd.DataFrame({'glomerulus': gl, 'score': s.reindex(gl).fillna(0.0).to_numpy(dtype=float)})


def indicator(glomeruli: Sequence[str]) -> pd.Series:
    """1 for each glomerulus of a set."""
    return pd.Series(1.0, index=pd.Index(list(glomeruli), name='glomerulus'), name='score')


def residual_profile(d: pd.Series, shares: pd.DataFrame) -> pd.Series:
    """R's rule: per glomerulus (rows of `shares`, glomeruli x odors), the Pearson correlation over the odors both
    define of the signed error `d` (by odor) with the glomerulus's share of each odor's bouton rate, z-scored over the
    glomeruli with a correlation (population SD); 0 for a glomerulus without one."""
    od = [o for o in d.index if o in shares.columns and np.isfinite(d[o])]
    x = d[od].to_numpy(dtype=float)
    A = shares[od].to_numpy(dtype=float)
    xc = x - x.mean()
    Ac = A - A.mean(axis=1, keepdims=True)
    den = np.sqrt((Ac ** 2).sum(axis=1) * (xc ** 2).sum())
    with np.errstate(invalid='ignore', divide='ignore'):
        r = np.where(den > 0, Ac @ xc / den, np.nan)
    ok = np.isfinite(r)
    z = np.zeros(len(r))
    if ok.sum() > 1 and np.std(r[ok]) > 0:
        z[ok] = (r[ok] - r[ok].mean()) / r[ok].std()
    return pd.Series(z, index=shares.index, name='score')


def bouton_shares(X: pd.DataFrame, bouton_glomerulus: Sequence[str]) -> pd.DataFrame:
    """Glomeruli x odors: each glomerulus's share of each odor's summed bouton rate change (boutons x odors `X`, clipped
    at 0)."""
    g = pd.DataFrame(np.clip(X.to_numpy(dtype=float), 0.0, None), columns=X.columns).groupby(
        np.asarray(bouton_glomerulus).astype(str)).sum()
    tot = g.sum(axis=0)
    return g / tot.where(tot > 0)


def onehot(values: pd.Series, prefix: str) -> pd.DataFrame:
    """One column per level of `values` (NaN as the level 'none')."""
    return pd.get_dummies(values.astype(object).fillna('none').astype(str), prefix=prefix, dtype=float)


# ---------------------------------------------------------------------------
# loaders (saved data only)

def _kb():
    from analyses import kc_breadth_weighting_report as KB
    return KB


def _e171():
    from experiments import E171_oracle_coresponders_stages as E171
    return E171


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 22), b''):
            h.update(blk)
    return h.hexdigest()


def out_dir(part: str) -> Path:
    d = H.shared_dir() / 'results' / EXPERIMENT / part
    d.mkdir(parents=True, exist_ok=True)
    return d


def cache_dir() -> Path:
    d = H.outputs_dir(EXPERIMENT) / 'step0_cache'
    d.mkdir(parents=True, exist_ok=True)
    return d


def on_hand_orn() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """E161's odors on hand: (glomeruli x stimulus keys, the ORN input; the stimuli table)."""
    E161 = _e161()
    X, st = E161.on_hand()
    if len(st) != X.shape[1]:
        raise RuntimeError('the odors on hand: the table and the input differ in length')
    X = X.copy()
    X.columns = pd.Index(list(st['key']), name='stimulus')
    return X, st


def left_out(st: pd.DataFrame, panel: str) -> List[str]:
    """The stimulus keys on hand that a panel's read leaves out (E161's `kept_stimuli` on the panel's odors)."""
    E161 = _e161()
    return E161.kept_stimuli(st, E161.panel_abbrevs(panel))


def glomerulus_territories() -> Tuple[pd.DataFrame, dict]:
    """Glomeruli x the hemibrain's APL units: each glomerulus's share of its boutons' APL<->PN synapses (both
    directions, calyx, APL_R) in each unit, units as pyolfsysm's `load_apl_unit_distances` (a synapse without a unit
    at the unit of the nearest centroid, as pyolfsysm assigns them); with a record of the files."""
    from pyolfsysm import mb_model as M
    units = M.load_apl_unit_distances().index
    cent = M.load_apl_unit_centroids()
    parts, rec = [], {}
    for direction, (fname, type_col, pn_col, xyz) in PN_APL_TABLES.items():
        p = M.prat_hemibrain_seg_dir / fname
        df = pd.read_parquet(p)
        df = M.filter_synapses_to_roi(df, 'CA(R)')
        apl_inst = 'instance_pre' if direction == 'APL>PN' else 'instance_post'
        df = df[df[apl_inst] == 'APL_R']
        df, _ = M.add_glomerulus_col_from_hemibrain_type(df, type_col, pn_col, check_no_multi_underscores=True)
        parts.append(pd.DataFrame({'glomerulus': df[M.glomerulus_col].astype(str).to_numpy(),
                                   'unit': df['anatomical_unit'].to_numpy(dtype=float),
                                   'ax': df[xyz[0]].to_numpy(), 'ay': df[xyz[1]].to_numpy(),
                                   'az': df[xyz[2]].to_numpy()}))
        rec[direction] = dict(path=str(p), sha256=_sha256_file(p), n_synapses=int(len(df)))
    syn = pd.concat(parts, ignore_index=True)
    shares = M._apl_unit_fracs(syn, ['glomerulus'], 'unit', ['ax', 'ay', 'az'], units, cent)
    shares.index = pd.Index([str(x[0]) if isinstance(x, tuple) else str(x) for x in shares.index], name='glomerulus')
    rec['n_units'] = int(len(units))
    rec['n_glomeruli'] = int(shares.shape[0])
    return shares, rec


def panel_lead(run) -> Tuple[pd.Series, str]:
    """A saved run's lead glomerulus per KC (`lead_glomerulus` on its claws' evoked drive summed over its odors, with
    APL off where saved, else on), with the condition used."""
    from kcq import stage_readings as R
    od = list(R.run_odors(run))
    try:
        cond = 'off'
        X = R.stage_changes(run, 'kc_claw', cond, od)
    except KeyError:
        cond = 'on'
        X = R.stage_changes(run, 'kc_claw', cond, od)
    kc_of = np.asarray(run.meta['kc_of_claw'])
    glom = np.asarray(run.meta['claw_glomerulus']).astype(str)
    if len(kc_of) != X.shape[0]:
        raise RuntimeError(f'{run.tag}: {len(kc_of)} claws in the metadata, {X.shape[0]} in the claw table')
    if not np.array_equal(np.asarray(X.index.get_level_values('kc_id')).astype(str), kc_of.astype(str)):
        raise RuntimeError(f"{run.tag}: the claw table's KCs are not the metadata's")
    D = np.clip(X.to_numpy(dtype=float), 0.0, None).sum(axis=1)
    return lead_glomerulus(kc_of, glom, D), cond


def soma_strength_error(runs: Mapping[str, object], half: str = R_HALF) -> Tuple[pd.Series, dict]:
    """The family's signed soma strength error by odor on megamat: the mean over `runs`' wirings of the strength part
    R_PART at the KC somata, read as E136's loss reads them (its `StageLoss.read` against the half's flies, the measure
    E139's), minus the half's flies' mean (in the part's own units). Returns (by odor, a record)."""
    from kcq import population_fit as P
    with _e161()._family_module() as F:
        flies = F.Flies(half, ['kc_soma'])
        reads = F.StageLoss(['kc_soma'], flies).read(runs)
        key = ('kc_soma', flies.panel, 'on')
        pops = [reads[w].populations[key] for w in runs]
        odors = list(pops[0].values.columns)
        ref = flies.reference('kc_soma', odors)
        part = R_PART if R_PART in ref.mean else next(p for p in ref.mean if p.startswith('strength/'))
        mv = P.mean_views([P.population_views(p, ref.odors, ref.breadth_edges, [part]) for p in pops])
        m = ref.mean[part]
        d = (mv[part].reindex(m.index) - m).rename('d')
        one = float(ref.one_fly[part])
    rec = dict(half=half, part=part, wirings=list(runs), one_fly_unit=one,
               d={str(k): float(v) for k, v in d.items()}, flies=list(ref.flies))
    return d, rec


def profile_r(log=print) -> Tuple[pd.Series, dict]:
    """Profile R on S's wirings: `residual_profile` of the family's signed soma strength error by odor
    (`soma_strength_error`, S against megamat's fit half) with the glomeruli's shares of each odor's bouton rate change
    with APL on (`bouton_shares`, the mean over S's runs)."""
    from kcq import stage_readings as R
    E171 = _e171()
    runs = {w: E171.base_run('F', 'megamat', w) for w in S_WIRINGS}
    d, rec = soma_strength_error(runs)
    shares = []
    for w, run in runs.items():
        X = R.stage_changes(run, 'pn_bouton', 'on', list(d.index))
        bg = np.asarray(run.meta['bouton_glomerulus']).astype(str)
        if len(bg) != X.shape[0]:
            raise RuntimeError(f'{w}: {len(bg)} boutons in the metadata, {X.shape[0]} in the bouton table')
        shares.append(bouton_shares(X, bg))
    sh = sum(s.fillna(0.0) for s in shares) / len(shares)
    r = residual_profile(d, sh)
    rec.update(runs={w: run.tag for w, run in runs.items()}, n_glomeruli_scored=int((r != 0).sum()))
    log(f'R: {rec["n_glomeruli_scored"]} glomeruli scored, error by odor ({rec["part"]}): '
        + ', '.join(f'{k} {v:+.3f}' for k, v in rec['d'].items()))
    return r, rec


def wiring_table(w: str, sets: Mapping, keep_megamat: Sequence[str], sims: Mapping[str, pd.DataFrame]
                 ) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """One wiring's KC table (index kc_id: kc_type, n_claws, b, b_v4, b_out_megamat, factor, w_counted, w_family, the
    targets in_H / in_N / in_NK / in_V, the co-responses co_F_megamat / co_K_megamat / co_F_validation2, the leads
    lead_megamat / lead_validation2, the pair scores), its claws per glomerulus, and a record of what was read."""
    KB, E171 = _kb(), _e171()
    fac = pd.read_parquet(KB.factors_path(w))
    kcs = fac.index
    oh = KB.onhand_counts(w).reindex(kcs)
    a16 = KB.apl16_columns(oh.columns)
    t = pd.DataFrame(index=kcs)
    t['kc_type'] = fac['kc_type'].astype(str)
    t['n_claws'] = fac['n_claws'].astype(int)
    t['b'] = oh[a16].sum(axis=1)
    if not np.allclose(t['b'].to_numpy(), fac['breadth'].to_numpy(dtype=float)):
        raise RuntimeError(f"{w}: the onhand pass's APL16 sums are not E161's saved breadth")
    v4 = [c for c in a16 if KB.stimulus_abbrev(c)[1] in KB.APL16_V2]
    if len(v4) != len(KB.APL16_V2):
        raise RuntimeError(f"{w}: {len(v4)} of validation2's APL16 odors in the onhand pass")
    t['b_v4'] = oh[v4].sum(axis=1)
    missing = [k for k in keep_megamat if k not in oh.columns]
    if missing:
        raise RuntimeError(f'{w}: stimuli {missing} not in the onhand pass')
    t['b_out_megamat'] = oh[list(keep_megamat)].sum(axis=1)
    t['factor'] = KB.breadth_factor(t['b'])
    t['w_counted'] = fac['wAPLKC_kc'].astype(float)
    t['w_family'] = t['w_counted'] * t['factor']
    t['in_H'] = t.index.isin(KB.half_weight_set(t['w_family']))
    rec: dict = dict(factors=dict(path=str(KB.factors_path(w)), sha256=_sha256_file(KB.factors_path(w))),
                     onhand=dict(path=str(KB.onhand_path(w)), sha256=_sha256_file(KB.onhand_path(w))))
    runs = {'F_megamat': E171.base_run('F', 'megamat', w), 'K_megamat': E171.base_run('K', 'megamat', w),
            'F_validation2': E171.base_run('F', 'validation2', w)}
    for key, run in runs.items():
        on, _ = E171.run_tables(run, 'on')
        t[f'co_{key}'] = E171.coresponses(on).reindex(kcs).fillna(0.0).to_numpy()
        t[f'n_odors_{key}'] = E171.n_odors(on).reindex(kcs).fillna(0).to_numpy()
        rec[key] = dict(tag=run.tag, source=getattr(run, 'source', None), n_odors=int(on.shape[1]))
    # the targets, checked against the lock's sets where the rule can be applied again
    for col, (base, name, key) in {'in_N': ('F', 'N', 'F_megamat'), 'in_NK': ('K', 'N', 'K_megamat'),
                                   'in_V': ('F', 'V', 'F_validation2')}.items():
        ids = list(sets[base][w][name])
        t[col] = t.index.isin(ids)
        on, _ = E171.run_tables(runs[key], 'on')
        again = E171.set_n(on)
        rec[f'{col}_rule_again_equal'] = bool(sorted(map(int, again)) == sorted(map(int, ids)))
        if name == 'N' and not rec[f'{col}_rule_again_equal']:
            raise RuntimeError(f"{w}: E171's N of base {base} is not its rule on the saved run")
        if int(t[col].sum()) != len(ids):
            raise RuntimeError(f"{w}: {len(ids) - int(t[col].sum())} KCs of E171's {base} {name} not in the table")
    run = runs['F_megamat']
    kc_of = np.asarray(run.meta['kc_of_claw'])
    glom = np.asarray(run.meta['claw_glomerulus']).astype(str)
    claws = claws_per_glomerulus(kc_of, glom, kcs)
    if not (claws.sum(axis=1).to_numpy() == t['n_claws'].to_numpy()).all():
        raise RuntimeError(f"{w}: the run's claws per KC are not E161's n_claws")
    for key, panel in (('F_megamat', 'megamat'), ('F_validation2', 'validation2')):
        lead, cond = panel_lead(runs[key])
        t[f'lead_{panel}'] = lead.reindex(kcs).to_numpy()
        rec[f'lead_{panel}_condition'] = cond
    for name, sim in sims.items():
        t[f'pair_{name}'] = pair_score(kc_of, glom, sim).reindex(kcs).to_numpy()
    t['e_claws'] = claws.reindex(columns=list(E_EIGHT), fill_value=0).sum(axis=1)
    return t, claws, rec


def all_tables(sets: Mapping, keep_megamat: Sequence[str], sims: Mapping[str, pd.DataFrame], fresh: bool = False,
               log=print) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Every wiring's KC table and claws per glomerulus, stacked (index wiring, kc_id); cached per wiring."""
    tabs, cls, recs = [], [], {}
    for w in WIRINGS:
        pt, pc, pr = (cache_dir() / f'{w}_{x}' for x in ('kc.parquet', 'claws.parquet', 'rec.json'))
        if not fresh and pt.exists() and pc.exists() and pr.exists() and \
                json.loads(pr.read_text()).get('cache_version') == CACHE_VERSION:
            t, c, r = pd.read_parquet(pt), pd.read_parquet(pc), json.loads(pr.read_text())
        else:
            t0 = time.time()
            t, c, r = wiring_table(w, sets, keep_megamat, sims)
            r['cache_version'] = CACHE_VERSION
            t.to_parquet(pt)
            c.columns = c.columns.astype(str)
            c.to_parquet(pc)
            pr.write_text(json.dumps(r, indent=1, default=str) + '\n')
            log(f'{w}: built in {time.time() - t0:.0f} s')
        t = t.copy()
        t.insert(0, 'wiring', w)
        tabs.append(t.set_index('wiring', append=True).reorder_levels(['wiring', 'kc_id']))
        c = c.copy()
        c.index = pd.MultiIndex.from_arrays([[w] * len(c), c.index], names=['wiring', 'kc_id'])
        cls.append(c)
        recs[w] = r
    kt = pd.concat(tabs)
    cl = pd.concat(cls).fillna(0.0)
    cl = cl.reindex(columns=sorted(cl.columns))
    return kt, cl, recs


# ---------------------------------------------------------------------------
# the analysis

def feature_sets(kt: pd.DataFrame, cl: pd.DataFrame) -> Dict[str, pd.DataFrame]:
    """The feature sets the logistic model is fitted on, as KC x feature tables (stacked wirings; NaN at the median)."""
    def num(cols):
        x = kt[list(cols)].astype(float)
        return x.fillna(x.median())
    claws = cl.reindex(kt.index).fillna(0.0)
    claws.columns = [f'claws_{c}' for c in claws.columns]
    b = np.log1p(kt[['b']].astype(float)).rename(columns={'b': 'log1p_b'})
    b_v4 = np.log1p(kt[['b_v4']].astype(float)).rename(columns={'b_v4': 'log1p_b_v4'})
    b_out = np.log1p(kt[['b_out_megamat']].astype(float)).rename(columns={'b_out_megamat': 'log1p_b_out'})
    lead_m = onehot(kt['lead_megamat'], 'lead_megamat')
    lead_v = onehot(kt['lead_validation2'], 'lead_validation2')
    tc = pd.concat([onehot(kt['kc_type'], 'type'), num(['n_claws'])], axis=1)
    pairs = num(['pair_coactivity', 'pair_territory'])
    return {
        'claws per glomerulus': claws,
        'b': b,
        "b without megamat's odors (validation2's 4 APL16 odors)": b_v4,
        "b over the stimuli megamat's read leaves out": b_out,
        'lead glomerulus (megamat)': lead_m,
        'lead glomerulus (validation2)': lead_v,
        'KC type and claw number': tc,
        'pair scores (co-activity, territory)': pairs,
        'claws per glomerulus + pair scores': pd.concat([claws, pairs], axis=1),
        'claws per glomerulus + b': pd.concat([claws, b], axis=1),
        'claws per glomerulus + KC type and claw number': pd.concat([claws, tc], axis=1),
        'everything': pd.concat([claws, b, b_v4, b_out, lead_m, lead_v, tc, pairs], axis=1),
    }


def _by_wiring(kt: pd.DataFrame, wirings: Sequence[str]) -> np.ndarray:
    return np.asarray(kt.index.get_level_values('wiring').isin(list(wirings)))


def read_on_t(kt: pd.DataFrame, score: pd.Series, target: str) -> dict:
    """A score's AUC for a target and the top KCs' share of the target's values at the target's size, per T wiring
    (with the set's own share, the best possible share at that size and chance)."""
    col, vcol = f'in_{target}', TARGET_VALUES[target]
    out = {}
    for w in T_WIRINGS:
        m = np.asarray(kt.index.get_level_values('wiring') == w)
        tw = kt[m]
        s = pd.Series(np.asarray(score)[m], index=tw.index)
        y = tw[col].to_numpy(dtype=bool)
        v = tw[vcol].astype(float)
        k = int(y.sum())
        tot = float(v.sum())
        out[w] = dict(auc=auc(s.to_numpy(), y), k=k, share_top=top_share(s, v, k),
                      share_set=float(v[y].sum() / tot) if tot > 0 else float('nan'),
                      share_best=float(np.sort(v.to_numpy())[::-1][:k].sum() / tot) if tot > 0 else float('nan'),
                      share_chance=k / len(tw))
    return out


def _summ(per: Mapping[str, dict], key: str) -> dict:
    v = np.array([per[w][key] for w in T_WIRINGS], dtype=float)
    return {f'{key}_mean': float(np.nanmean(v)), f'{key}_min': float(np.nanmin(v)), f'{key}_max': float(np.nanmax(v)),
            **{f'{key}_{w}': float(per[w][key]) for w in T_WIRINGS}}


def model_tables(kt: pd.DataFrame, feats: Mapping[str, pd.DataFrame], log=print
                 ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(auc.csv, shares.csv, cross_read.csv): each target x feature set's model fitted on S and read on T."""
    sm = _by_wiring(kt, S_WIRINGS)
    groups = np.asarray(kt.index.get_level_values('wiring'))
    auc_rows, share_rows, cross_rows = [], [], []
    for target in TARGETS:
        y = kt[f'in_{target}'].to_numpy(dtype=bool)
        for name, F in feats.items():
            t0 = time.time()
            X = F.to_numpy(dtype=float)
            model, C, inner = fit_logistic(X[sm], y[sm], groups[sm])
            score = model.predict_proba(X)[:, 1]
            per = read_on_t(kt, score, target)
            base = dict(target=target, feature_set=name, n_features=int(X.shape[1]), C=C,
                        inner_auc_S=inner[C])
            auc_rows.append(dict(base, **_summ(per, 'auc')))
            share_rows.append(dict(base, **_summ(per, 'share_top'), **_summ(per, 'share_set'),
                                   **_summ(per, 'share_best'), **_summ(per, 'share_chance')))
            for other in TARGETS:
                po = read_on_t(kt, score, other)
                cross_rows.append(dict(fitted_on=target, feature_set=name, read_on=other, **_summ(po, 'auc'),
                                       **_summ(po, 'share_top')))
            log(f'{target} | {name}: C={C:.3g}, AUC on T {auc_rows[-1]["auc_mean"]:.3f} ({time.time() - t0:.0f} s)')
    return pd.DataFrame(auc_rows), pd.DataFrame(share_rows), pd.DataFrame(cross_rows)


def set_scores(kt: pd.DataFrame, cl: pd.DataFrame, profiles: Mapping[str, pd.Series]) -> pd.DataFrame:
    """One-feature scores read on each target on T without fitting: each profile as a KC's summed log-factor (for the
    sets, the KC's claws from the set), and b, with table A's clean entry for the target's panel."""
    claws = cl.reindex(kt.index).fillna(0.0)
    scores = {f'{k} (KC summed score)': kc_score(claws, p) for k, p in profiles.items()}
    scores['b'] = kt['b'].astype(float)
    scores["b without megamat's odors"] = kt['b_v4'].astype(float)
    scores["b over the stimuli megamat's read leaves out"] = kt['b_out_megamat'].astype(float)
    rows = []
    for name, s in scores.items():
        prof = name.split(' ')[0]
        for target in TARGETS:
            per = read_on_t(kt, s.to_numpy(), target)
            rows.append(dict(score=name, target=target, panel=TARGET_PANEL[target],
                             clean=CLEAN.get(prof, {}).get(TARGET_PANEL[target], ''),
                             **_summ(per, 'auc'), **_summ(per, 'share_top'), **_summ(per, 'share_set')))
    return pd.DataFrame(rows)


def lead_table(kt: pd.DataFrame, driven: Sequence[str]) -> pd.DataFrame:
    """Per panel (megamat and K0's megamat with megamat's leads, validation2 with its own) and wiring group (S, T,
    all), each lead glomerulus's KCs and its led KCs' share of the co-responses (`lead_shares`)."""
    rows = []
    for panel, lead_col, vcol in (('megamat', 'lead_megamat', 'co_F_megamat'),
                                  ('megamat, K0', 'lead_megamat', 'co_K_megamat'),
                                  ('validation2', 'lead_validation2', 'co_F_validation2')):
        for grp, ws in (('S', S_WIRINGS), ('T', T_WIRINGS), ('all', WIRINGS)):
            sub = kt[_by_wiring(kt, ws)]
            sh = lead_shares(sub[lead_col], sub[vcol].astype(float)).reset_index()
            sh.insert(0, 'wirings', grp)
            sh.insert(0, 'panel', panel)
            sh['log_ratio'] = np.log(sh['ratio'].where(sh['ratio'] > 0))
            sh['in_E'] = sh['glomerulus'].isin(E_EIGHT)
            sh['driven'] = sh['glomerulus'].isin(list(driven))
            rows.append(sh.sort_values('share_values', ascending=False))
    return pd.concat(rows, ignore_index=True)


def make_profiles(kt: pd.DataFrame, cl: pd.DataFrame, driven: Sequence[str], claws_real: pd.Series,
                  orn: pd.DataFrame, st: pd.DataFrame, with_r: bool = True) -> Tuple[Dict[str, pd.Series], dict]:
    """The profiles (C, Cv, B, P, E, D_megamat, D_validation2, X8_1, X8_2 and, with `with_r`, R) as glomerulus ->
    score, with a record."""
    sm = _by_wiring(kt, S_WIRINGS)
    S = kt[sm]
    prof: Dict[str, pd.Series] = {}
    rec: dict = {}
    prof['C'] = profile_c(S['lead_megamat'], S['co_F_megamat'].astype(float))
    prof['Cv'] = profile_c(S['lead_validation2'], S['co_F_validation2'].astype(float))
    y = log_breadth_factor(kt['b'], pd.Series(kt.index.get_level_values('wiring'), index=kt.index))
    claws = cl.reindex(kt.index).fillna(0.0)
    coef, icpt, alpha, inner = ridge_profile(claws[sm], y[sm].to_numpy(), np.asarray(S.index.get_level_values('wiring')))
    from sklearn.metrics import r2_score
    pred = claws.to_numpy(dtype=float) @ coef.to_numpy() + icpt
    r2_t = {w: float(r2_score(y[_by_wiring(kt, [w])], pred[_by_wiring(kt, [w])])) for w in T_WIRINGS}
    prof['B'] = coef
    rec['B'] = dict(intercept=icpt, alpha=alpha, inner_r2_S=inner[alpha], r2_T=r2_t,
                    r2_T_mean=float(np.mean(list(r2_t.values()))))
    prof['P'] = permuted_profile(prof['C'], driven, P_SEED)
    prof['E'] = indicator(E_EIGHT)
    for panel in ('megamat', 'validation2'):
        keep = left_out(st, panel)
        mean = orn[keep].astype(float).mean(axis=1)
        prof[f'D_{panel}'] = indicator(top_by(mean, N_SET, driven))
        rec[f'D_{panel}'] = dict(n_stimuli=len(keep), glomeruli=list(prof[f'D_{panel}'].index),
                                 mean_orn={g: float(mean[g]) for g in prof[f'D_{panel}'].index})
    e_claws = float(claws_real.reindex(list(E_EIGHT)).fillna(0).sum())
    pool = [g for g in driven if g not in E_EIGHT]
    for name, seed in X8_SEEDS.items():
        gl = matched_draw(claws_real, pool, N_SET, e_claws, X8_TOL, seed)
        prof[name] = indicator(gl)
        rec[name] = dict(seed=seed, glomeruli=gl, claws=float(claws_real.reindex(gl).sum()), e_claws=e_claws,
                         tol=X8_TOL, pool='driven glomeruli outside E')
    rec['C'] = dict(n_glomeruli_scored=int(len(prof['C'])), clipped=int((prof['C'].abs() >= CLIP - 1e-12).sum()))
    rec['Cv'] = dict(n_glomeruli_scored=int(len(prof['Cv'])), clipped=int((prof['Cv'].abs() >= CLIP - 1e-12).sum()))
    rec['P'] = dict(seed=P_SEED, among=list(driven))
    if with_r:
        try:
            prof['R'], rec['R'] = profile_r()
        except Exception as e:  # the other profiles stand; the failure is recorded and printed
            rec['R'] = dict(error=f'{type(e).__name__}: {e}')
            print(f"R not written: {rec['R']['error']}", flush=True)
    return prof, rec


PROFILE_TEXT: Dict[str, str] = {
    'C': "per glomerulus, ln(its megamat-led KCs' share of the family's megamat co-responses / their share of the "
         "KCs with a lead), S pooled, clipped at +-ln 4",
    'Cv': "C's rule on the family's validation2 run and validation2's leads, S pooled",
    'B': "ridge coefficients of 2 ln((b + 1) / mean(b + 1)) on a KC's claws per glomerulus over S's KCs (a per-claw "
         "log-factor, unscaled; the intercept in 'records')",
    'P': 'C permuted among the driven glomeruli, one draw',
    'E': "E14's eight shared-drive glomeruli (E75's E15_EIGHT) at 1",
    'D_megamat': "the eight driven glomeruli with the largest mean ORN response over the stimuli on hand that "
                 "megamat's read leaves out, at 1",
    'D_validation2': "the same for validation2's read",
    'X8_1': "eight driven glomeruli outside E drawn at random, summed claws (hemibrain) within 5 % of E's, at 1",
    'X8_2': 'a second such draw',
    'R': "per glomerulus, the correlation over megamat's odors of the family's signed soma strength error (S's mean "
         "strength by odor at the KC somata minus megamat's fit half's flies) with the glomerulus's share of each "
         "odor's bouton rate change (APL on, S's mean), z-scored over the glomeruli",
}


def write_guarded(path: Path, text: str, overwrite: bool = False) -> Path:
    """Writes `text` to `path`; where the file exists with other contents (the screen's lock records the profiles'
    and profiles.json's sha256), RuntimeError unless `overwrite`."""
    if path.exists() and path.read_text() != text and not overwrite:
        raise RuntimeError(f'{path}: written before with other contents (the lock may record it); '
                           'pass --overwrite-profiles if that is meant')
    if not path.exists() or path.read_text() != text:
        path.write_text(text)
    return path


def write_profile_file(path: Path, df: pd.DataFrame, overwrite: bool = False) -> Path:
    """Writes a profile's table (`profile_frame`) to `path` as CSV (`write_guarded`)."""
    return write_guarded(path, df.to_csv(index=False, float_format='%.10g'), overwrite)


def write_profiles(prof: Mapping[str, pd.Series], glomeruli: Sequence[str], rec: Mapping, driven: Sequence[str],
                   claws_real: pd.Series, overwrite: bool = False) -> dict:
    """Writes each profile to profiles/<name>.csv (glomerulus, score; `write_profile_file`) and profiles.json (no
    time stamp, so that the same profiles give the same bytes); returns the files' records."""
    d = out_dir('profiles')
    files = {}
    for name, s in prof.items():
        p = write_profile_file(d / f'{name}.csv', profile_frame(s, glomeruli), overwrite)
        files[name] = dict(path=str(p), sha256=_sha256_file(p), text=PROFILE_TEXT[name],
                           clean=CLEAN.get(name, {}), nonzero=int((s.reindex(glomeruli).fillna(0) != 0).sum()))
    meta = dict(experiment=EXPERIMENT, script=SCRIPT,
                format='CSV, columns glomerulus,score; one row per glomerulus of the wirings, 0 where unscored; a '
                       "score is a log-factor per claw (E75's profile_factors)",
                s_wirings=list(S_WIRINGS), t_wirings=list(T_WIRINGS), driven=list(driven),
                claws_hemibrain={g: float(claws_real.get(g, 0.0)) for g in sorted(glomeruli)},
                profiles=files, records=rec)
    write_guarded(d / 'profiles.json', json.dumps(meta, indent=1, default=str) + '\n', overwrite)
    return files


def add_profile_r(overwrite: bool = False) -> dict:
    """Profile R alone (`profile_r`), written beside the profiles of a whole run (profiles.json updated)."""
    d = out_dir('profiles')
    meta = json.loads((d / 'profiles.json').read_text())
    glomeruli = sorted(meta['claws_hemibrain'])
    r, rec = profile_r()
    p = write_profile_file(d / 'R.csv', profile_frame(r, glomeruli), overwrite)
    meta['profiles']['R'] = dict(path=str(p), sha256=_sha256_file(p), text=PROFILE_TEXT['R'], clean=CLEAN['R'],
                                 nonzero=int((r.reindex(glomeruli).fillna(0) != 0).sum()))
    meta['records']['R'] = rec
    meta['r_added'] = dict(commits=H.code_commits())
    write_guarded(d / 'profiles.json', json.dumps(meta, indent=1, default=str) + '\n', overwrite)
    print(f'R written: {p}', flush=True)
    return rec


def main(argv: Optional[Sequence[str]] = None) -> dict:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--fresh', action='store_true', help='rebuild the per-wiring tables')
    ap.add_argument('--part', choices=('all', 'r'), default='all',
                    help="'r': profile R alone, added to the profiles written by a whole run (it rewrites "
                         "profiles.json, so it needs --overwrite-profiles)")
    ap.add_argument('--overwrite-profiles', action='store_true',
                    help='replace profile files written before with other scores (the lock may record them)')
    args = ap.parse_args(argv)
    t0 = time.time()
    if args.part == 'r':
        return add_profile_r(args.overwrite_profiles)
    from experiments import E75_glomerulus_apl_profile as E75
    if tuple(E75.E15_EIGHT) != E_EIGHT:
        raise RuntimeError("E_EIGHT is not E75's E15_EIGHT")
    lock171 = H.HERE / 'experiments' / 'E171_lock.json'
    sets = json.loads(lock171.read_text())['sets']
    orn, st = on_hand_orn()
    keep_m = left_out(st, 'megamat')
    coact = coactivity(orn[keep_m])
    terr_shares, terr_rec = glomerulus_territories()
    terr = cosine_similarity(terr_shares)
    print(f'glomerulus tables: {time.time() - t0:.0f} s ({len(keep_m)} stimuli left out by megamat, '
          f'{terr_rec["n_units"]} APL units, {terr_rec["n_glomeruli"]} glomeruli with territories)', flush=True)
    kt, cl, recs = all_tables(sets, keep_m, {'coactivity': coact, 'territory': terr}, fresh=args.fresh)
    glomeruli = [str(g) for g in cl.columns]
    claws_real = cl[_by_wiring(cl, ['real'])].sum(axis=0)
    driven = sorted(g for g in orn.index.astype(str) if claws_real.get(g, 0.0) >= MIN_CLAWS)
    print(f'tables: {time.time() - t0:.0f} s; {len(kt)} KCs, {len(glomeruli)} glomeruli, {len(driven)} driven',
          flush=True)
    prof, prec = make_profiles(kt, cl, driven, claws_real, orn, st)
    pfiles = write_profiles(prof, glomeruli, prec, driven, claws_real, args.overwrite_profiles)
    feats = feature_sets(kt, cl)
    auc_t, share_t, cross_t = model_tables(kt, feats)
    sc = set_scores(kt, cl, prof)
    leads = lead_table(kt, driven)
    clean = pd.DataFrame([dict(set=k, **v) for k, v in CLEAN.items()])
    out = out_dir('step0')
    kt.reset_index().to_parquet(out / 'kc_table.parquet')
    for name, df in (('auc', auc_t), ('shares', share_t), ('cross_read', cross_t), ('set_scores', sc),
                     ('lead_glomeruli', leads), ('clean_panels', clean)):
        df.to_csv(out / f'{name}.csv', index=False)
    summ = dict(
        n_kcs={w: int((kt.index.get_level_values('wiring') == w).sum()) for w in WIRINGS},
        target_sizes={t: {w: int(kt.loc[w, f'in_{t}'].sum()) for w in WIRINGS} for t in TARGETS},
        n_left_out_megamat=len(keep_m), driven=driven, profiles=prec,
        auc=auc_t[['target', 'feature_set', 'auc_mean', 'auc_min', 'auc_max']].to_dict('records'),
        rule_again={w: {k: v for k, v in r.items() if k.endswith('_rule_again_equal')} for w, r in recs.items()},
        lead_conditions={w: {k: v for k, v in r.items() if k.endswith('_condition')} for w, r in recs.items()})
    (out / 'summary.json').write_text(json.dumps(summ, indent=1, default=str) + '\n')
    prov = dict(script=SCRIPT, experiment=EXPERIMENT, part='step 0 (no simulation)', host=socket.gethostname(),
                time=datetime.now().strftime('%Y-%m-%d %H:%M'), seconds=round(time.time() - t0, 1),
                commits=H.code_commits(), s_wirings=list(S_WIRINGS), t_wirings=list(T_WIRINGS),
                c_grid=list(C_GRID), alpha_grid=list(ALPHA_GRID), seed=SEED, p_seed=P_SEED, x8_seeds=X8_SEEDS,
                x8_tol=X8_TOL, min_claws=MIN_CLAWS, clip=CLIP, e_eight=list(E_EIGHT), runs=recs,
                territories=terr_rec, e171_lock=dict(path=str(lock171), sha256=_sha256_file(lock171)),
                left_out_megamat=list(keep_m), profiles=pfiles,
                orn_on_hand_sha256=hashlib.sha256(pd.util.hash_pandas_object(orn).to_numpy().tobytes()).hexdigest(),
                simulations='none: saved runs and tables only')
    (out / 'provenance.json').write_text(json.dumps(prov, indent=1, default=str) + '\n')
    print(f'done in {time.time() - t0:.0f} s: {out}', flush=True)
    return summ


if __name__ == '__main__':
    main()

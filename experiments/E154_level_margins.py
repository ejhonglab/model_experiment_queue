#!/usr/bin/env python3
"""E154's steps 2 and 5 (viki's part; experiment_priorities.md, E154, design steps 2 and 5; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 16:33; viki's part claimed 2026-11-29 16:56). The lock, the split, the
gates, the classes under a gate and the score are disco's (experiments/E154_sharing_level_pattern.py, `S` here);
disco's `--part score` calls `score_steps_2_5(lock)`. No simulation, no fit, no gate adopted: strength by odor alone
chooses and gates, and the classes as scored stand. A class under a gate other than the adopted one is written by
disco's `wording`.

Step 2, what the level follows (the level on who responds, `sharing/who`):
- the responders: each saved setting's runs read again (no model run) as the saved parts were read (E148's
  `read_views` at megamat: E134's default reading, the curve, noise and criterion of all the stage's flies, E136's seed
  index of the wiring; E152's `read_heldout_parts` at the held-out somata: validation2's set k as scored (all 20 flies'
  curve), sets i and j by their own flies, the mixtures and the APL16 panel with all their flies), the population's
  `responds` table on the odors its reading's flies have; the flies' own responders from the data loaders the
  references were built from (E134's `fly_side_read`; validation2's sets E151's fly populations);
- the settings: E150's 27 on T (megamat: the 25 of them saved on T; E149's We24 and Xe21 were read on S there), at
  megamat's boutons, claws and somata and at the held-out somata (validation2's six, the control mixtures, the APL16
  somata with APL on and off; the kiwi mixtures and validation2's sets i and j beside), every fly of every reading;
- the level expected from the margins (the lock's): for a table of responders, units by odors, the mean level over
  N_SHUFFLES shuffles that keep each unit's number of odors and each odor's number of responders. The shuffle is a
  swap randomization by odor-pair trades (the curveball algorithm in its column form; `margin_shuffle`): a trade picks
  two odors at random and deals the units that respond to exactly one of them out again at random, each odor keeping
  its count, so both margins (and any missing cells) are kept exactly; the moves are symmetric, so the stationary
  distribution is uniform over the tables with those margins, and a checkerboard swap is one trade. One chain per
  table, seeded from its labels (`table_seed`), BURN_PER_ODOR trades per odor before the first shuffle kept and
  THIN_PER_ODOR between shuffles; each kept shuffle's per-pair cosine distances are averaged into the expected
  distances. Mixing is checked on planted tables against the exact uniform expectation (the tests) and on real tables
  against independent chains (`--part identities`); every table's lag-1 autocorrelation of the kept levels is saved;
- the level's error split: with mu the flies' mean distance per pair and unit the part's one-fly unit as scored, the
  level L = mean(d - mu) / unit over the pairs both define (disco's split's signed level), the margins' part M the same
  of the expected distances against the flies' mean expected distances, and the rest R = L - M (`margins_split`);
- "the level is breadth's" (the lock's class, a reading): over the saved settings (their means over T) the rho between
  the level (the mean distance) and the level expected from the margins is BREADTHS_RHO or more, and at the median
  setting the margins' part is BREADTHS_SHARE or more of the squared level error: per setting mean_T(M L) / mean_T(L^2),
  the margins' share in the exact split L^2 = M L + R L (mean_T(M^2) / mean_T(L^2) beside); outcome (e): it holds at
  megamat's somata and at two or more of the four held-out soma readings;
- across panels the rho over the settings between the readings' levels (and their margins' parts and rests); across
  flies each fly's level against its response rate and its breadth (the mean number of odors among its responding
  units), with each fly's level against the others split the same way; the part on how strongly is described only.

Step 5, megamat's pick, the panels and what a hold carries, under each of disco's GATES (E153's step 4 and 5 by
import: `E153m.step4` and `E153m.step5` with disco's module, E153's helpers for the draws):
- megamat's pick against each half, its class under the gate, "found again" and its places at the held-out somata
  (E153's, with disco's `megamat_stage_error`, `values_under`, `classes` and `wording`);
- the agreement by E150's rule between megamat's order (per half) and each held-out reading's, and between the held-out
  readings themselves, over the nine and over the 27, on E150's draws (megamat's side resampled within the half; the
  readings in E150's 'read_by_halves' by their halves), each draw's errors with the split kept (`draw_columns`);
  strength with breadth is read once (the entry's): its rho against all the flies, no draws and no class;
- outcome (h): under strength with the pattern of sharing, megamat agrees with each of the four held-out readings over
  the nine against both halves, and megamat's pick is found again against both halves; beside, as a description,
  whether the three settings without a rise of the inhibition among KCs (E139's F and B, E141's G, at pn_inhadd 1000)
  are the three highest at every soma reading;
- what a hold carries (E153's step 5) for every record that would hold under a gate other than the adopted one, with a
  missing low-concentration response taken from E102's saved ladder (results/E139_normalization_ladder/
  step0_e102_ladder.csv; F at pn_inhadd 314 is the case the entry names).

Outputs (`score_steps_2_5(lock)`, `--part steps25`; disco's `results_dir()`): step2_levels.csv, step2_margins.csv,
step2_flies.csv, step5_picks.csv, step5_places.csv, step5_agreement.csv, step5_carries.csv, steps25_classes.json and
provenance_steps25.json; every table has a `key` column of ASCII row names. The shuffles' per-pair expected distances
are kept in outputs/E154_sharing_level_pattern/step2_chunks/ (resumable). `--part identities` prints the identities
on the real data and writes nothing.

Usage (from the repository root, with -m; needs disco's committed lock and step 0):
    ./venv/bin/python -u -m experiments.E154_level_margins --part identities
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E154_level_margins --part steps25 --jobs 4
"""
from __future__ import annotations

import argparse
import json
import os
import time
import zlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E150_heldout_panels_calyx as E150
from experiments import E153_megamat_pick as E153m
from experiments import E154_sharing_level_pattern as S
from kcq import harness as H

G3, B, P = S.G3, S.B, S.P
SCRIPT = 'experiments/E154_level_margins.py'
FAMILY = S.FAMILY
T_WIRINGS = S.T_WIRINGS
GATES: Tuple[str, ...] = S.GATES
ADOPTED = S.ADOPTED
OTHER_GATES: Tuple[str, ...] = tuple(g for g in GATES if g != ADOPTED)
READ_ONCE_GATES: Tuple[str, ...] = ('strength_breadth',)          # the entry's "read once": no draws through the flies
HALVES: Tuple[str, ...] = E153m.HALVES
NINE: Tuple[str, ...] = E153m.NINE
SETS: Dict[str, Tuple[str, ...]] = E153m.SETS                     # 'nine' and 'all' (E150's 27)
SETTINGS: Tuple[str, ...] = tuple(E150.SETTINGS)
HOLDS_READINGS: Tuple[str, ...] = E153m.HOLDS_READINGS            # validation2/k, cmix, apl16/on, apl16/off
HELDOUT_READINGS: Tuple[str, ...] = E153m.HELDOUT_READINGS        # those and the kiwi mixtures beside
N_BOOT, BOOT_SEED = E153m.N_BOOT, E153m.BOOT_SEED
AGREE_MEDIAN, AGREE_SHARE = E153m.AGREE_MEDIAN, E153m.AGREE_SHARE
DRAW_CHUNK = E153m.DRAW_CHUNK
NO_RISE: Tuple[str, ...] = ('E139:F_inhadd1000', 'E139:B_inhadd1000', 'E141:G_inhadd1000')   # F, B and G
OUTCOME_GATE = 'strength_pattern'

# step 2
WHO, HOW = S.SHARING_PARTS
STEP2_STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw', 'kc_soma')
STEP2_MEGAMAT: Tuple[str, ...] = tuple(f'megamat/{s}' for s in STEP2_STAGES)
STEP2_HELDOUT: Tuple[str, ...] = ('validation2/k', 'cmix', 'apl16/on', 'apl16/off')   # the lock's soma readings
STEP2_BESIDE: Tuple[str, ...] = ('kmix', 'validation2/i', 'validation2/j')
STEP2_READINGS: Tuple[str, ...] = STEP2_MEGAMAT + STEP2_HELDOUT + STEP2_BESIDE
MEGAMAT_SOMA = 'megamat/kc_soma'
INPUT_OF: Dict[str, str] = {'validation2/k': 'validation2', 'validation2/i': 'validation2',
                            'validation2/j': 'validation2', 'cmix': 'mixtures', 'kmix': 'mixtures',
                            'apl16/on': 'apl16', 'apl16/off': 'apl16'}
INPUTS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
N_SHUFFLES = 200                 # the lock's "200 shuffles"
SHUFFLE_SEED = 0
BURN_PER_ODOR = 100              # trades per odor before the first shuffle kept
THIN_PER_ODOR = 10               # trades per odor between shuffles kept
BREADTHS_RHO = 0.8               # "the level is breadth's": the rho over the settings ...
BREADTHS_SHARE = 2.0 / 3.0       # ... and the margins' share of the squared level error at the median setting
E145_CELLS_AT_MEGAMAT = ('E145_X', 'E145_F', 'E145_W')
IDENTITY_TOL = 1e-12
CONFIG_VERSION = 1
OUTPUTS: Dict[str, str] = dict(levels='step2_levels.csv', margins='step2_margins.csv', flies='step2_flies.csv',
                               picks='step5_picks.csv', places='step5_places.csv', agreement='step5_agreement.csv',
                               carries='step5_carries.csv', classes='steps25_classes.json',
                               provenance='provenance_steps25.json')
LADDER = ('E139_normalization_ladder', 'step0_e102_ladder.csv')
LADDER_LOW: Dict[str, str] = {'low_on': 'e102_low_on', 'low_off': 'e102_low_off',
                              'low_off_over_on': 'e102_low_off_over_on', 'low_flies_on': 'e102_low_flies_on',
                              'low_flies_off': 'e102_low_flies_off', 'low_class_on': 'e102_low_class_on',
                              'low_class_off': 'e102_low_class_off'}
# the readings where the entry and the lock are silent, fixed here (steps25_classes.json 'choices')
CHOICES: Tuple[str, ...] = (
    "step 2's settings: E150's 27 on T at every reading where all four T wirings are saved (megamat: 25, E149's We24 "
    "and Xe21 having been read on S there); the readings against all the reading's flies (each reading's 'all', the "
    "curve, noise and criterion of all its flies), not against the halves",
    "the shuffle: odor-pair trades (the curveball algorithm's column form), one chain per table seeded by "
    "zlib.crc32 of 'reading|name|wiring' (flies 'reading|fly') with SHUFFLE_SEED, BURN_PER_ODOR trades per odor of "
    "burn-in and THIN_PER_ODOR between the N_SHUFFLES shuffles kept; a cell a fly was not given stays missing and no "
    "trade moves it",
    "the level's error split on the pairs both the model and the flies define: L = mean(d - mu) / unit (disco's "
    "signed level), M the same of the expected distances against the flies' mean expected distances, R = L - M",
    "\"the level\" in the class's rho is the setting's mean distance over those pairs and \"the level expected from "
    "the margins\" its expected mean distance, each the mean over T (the same order as L and M where the pairs agree)",
    "the margins' part of the squared level error: per setting mean_T(M L) / mean_T(L^2), the margins' share in the "
    "exact split L^2 = M L + R L, on the mean over T of the squares as the lock's JUDGMENTS 5 reads 'the level's'; the "
    "median over the settings; mean_T(M^2) / mean_T(L^2) beside",
    "outcome (e): the class at megamat's somata and at two or more of validation2's six, the control mixtures and the "
    "APL16 somata with APL on and off; megamat's boutons and claws, the kiwi mixtures and validation2's sets i and j "
    "beside",
    "across flies: a fly's response rate the share of its unit-odor cells that respond, its breadth the mean number of "
    "odors among its units that respond to one or more; rho and Pearson r over the reading's flies",
    "the part on how strongly, described: per reading the rho over the settings between its signed level (disco's "
    "split) and the level on who responds, and between it and the margins' part on who responds",
    "step 5's classes: disco's step3_classes (its 'no class' where an identity failed in step 0), the classes step 3 "
    "writes, compared with step3_classes.csv where it exists",
    "step 5's gates: disco's GATES; strength with breadth read once (its picks, places and the agreement's rho against "
    "all the flies; no draws, no agreement class)",
    "the agreement between the held-out readings: every pair of the five (the kiwi mixtures beside), E150's rule and "
    "draws (`pair_index`), the APL16 somata with APL on against APL off included and marked as one panel",
    "outcome (h): under strength with the pattern of sharing, 'agree' over the nine between megamat (against each "
    "half) and each of the four held-out readings, and megamat's pick found again against both halves (E153's rule); "
    "the agreement between the held-out readings beside",
    "the settings without a rise of the inhibition among KCs: E139's F and B and E141's G at pn_inhadd 1000; 'highest' "
    "the three largest values among the nine (the mean over T, against all the flies), at megamat's somata, "
    "validation2's six, both mixture panels and the APL16 somata with APL on and off",
    "step 5's low-concentration response: E153's sources first; where they have none, E102's saved ladder (the "
    "variant's e102_low_* columns), which is where F at pn_inhadd 314 comes from",
)

_C: Dict[object, object] = {}


# ---------------------------------------------------------------------------
# the shuffle that keeps the margins

@dataclass
class Shuffled:
    """A table of responders shuffled with its margins kept.

    Attributes:
        expected: per pair of odors (kcq.population_fit's `odor_pairs` order) the mean cosine distance over the kept
            shuffles (NaN where the pair is undefined, as in the table itself).
        levels: each kept shuffle's level (its mean distance over the defined pairs).
        n_trades: the trades made; burn_in and thin the trades before the first shuffle kept and between them.
        autocorr1: the lag-1 autocorrelation of `levels` (NaN if they do not vary).
        tables: the kept shuffles (boolean units x odors), only with `keep`.
    """
    expected: np.ndarray
    levels: np.ndarray
    n_trades: int
    burn_in: int
    thin: int
    autocorr1: float
    tables: List[np.ndarray] = field(default_factory=list)

    @property
    def level(self) -> float:
        ok = np.isfinite(self.expected)
        return float(np.mean(self.expected[ok])) if ok.any() else np.nan


def table_seed(*labels) -> int:
    """A table's shuffle seed from its labels (deterministic on every host)."""
    return int(zlib.crc32('|'.join(str(x) for x in labels).encode())) + SHUFFLE_SEED


def level_of(X: np.ndarray) -> float:
    """A table's level on who responds: the mean cosine distance over the defined pairs (disco's `setting_levels`)."""
    from kcq import population_fit as PF
    d = PF.cosine_pairs(np.asarray(X, dtype=float))
    return float(np.nanmean(d)) if np.isfinite(d).any() else np.nan


def margin_shuffle(X: np.ndarray, n: int = N_SHUFFLES, seed: int = 0, burn_in: Optional[int] = None,
                   thin: Optional[int] = None, keep: bool = False, check: bool = True) -> Shuffled:
    """`n` shuffles of a table of responders (units x odors: 1, 0, NaN where a unit was not given an odor) that keep
    each unit's number of odors and each odor's number of responders, by odor-pair trades (the curveball algorithm in
    its column form): a trade takes two odors at random and deals the units that respond to exactly one of them (and
    were given both) out again at random, each odor keeping its count. The moves are symmetric, so the chain's
    stationary distribution is uniform over the tables with the same margins and missing cells. One chain from the
    table itself: `burn_in` trades (default BURN_PER_ODOR per odor), then a shuffle kept every `thin` trades (default
    THIN_PER_ODOR per odor). `check` asserts both margins and the missing cells at every shuffle kept."""
    from kcq import population_fit as PF
    X = np.asarray(X, dtype=float)
    D = np.isfinite(X)
    if not np.all((X[D] == 0.0) | (X[D] == 1.0)):
        raise ValueError('a table of responders holds 1, 0 or NaN')
    m = X.shape[1]
    burn = BURN_PER_ODOR * m if burn_in is None else int(burn_in)
    th = THIN_PER_ODOR * m if thin is None else int(thin)
    if th < 1:
        raise ValueError('thin must be one trade or more')
    Y = np.asfortranarray(np.where(D, X, 0.0) > 0.5)
    Df = np.asfortranarray(D)
    full = bool(D.all())
    rows0, cols0 = Y.sum(axis=1), Y.sum(axis=0)
    rng = np.random.default_rng(seed)
    total = burn + n * th if m >= 2 else 0
    a = rng.integers(0, max(m, 1), total)
    b = rng.integers(0, max(m - 1, 1), total)
    b = b + (b >= a)
    dists, levels, kept = [], [], []

    def sample():
        if check and (not np.array_equal(Y.sum(axis=1), rows0) or not np.array_equal(Y.sum(axis=0), cols0)
                      or (Y & ~Df).any()):
            raise RuntimeError('a shuffle changed a margin or a missing cell')
        d = PF.cosine_pairs(np.where(Df, Y, np.nan).astype(float))
        dists.append(d)
        levels.append(float(np.nanmean(d)) if np.isfinite(d).any() else np.nan)
        if keep:
            kept.append(Y.copy())

    for i in range(total):
        ai, bi = a[i], b[i]
        ya, yb = Y[:, ai], Y[:, bi]
        x = ya ^ yb
        if not full:
            x &= Df[:, ai] & Df[:, bi]
        idx = np.flatnonzero(x)
        if len(idx) > 1:
            ka = int(np.count_nonzero(ya[idx]))
            if 0 < ka < len(idx):
                p = rng.permutation(idx)
                Y[idx, ai] = False
                Y[idx, bi] = True
                Y[p[:ka], ai] = True
                Y[p[:ka], bi] = False
        if i >= burn and (i - burn + 1) % th == 0:
            sample()
    if m < 2 or total == 0:
        for _ in range(n):
            sample()
    E = np.asarray(dists, dtype=float)
    with np.errstate(invalid='ignore'):
        exp = np.nanmean(E, axis=0) if len(E) and E.shape[1] else np.zeros(0)
    lv = np.asarray(levels, dtype=float)
    ac = np.nan
    if len(lv) > 2 and np.nanstd(lv) > 1e-12:
        ac = float(np.corrcoef(lv[:-1], lv[1:])[0, 1])
    return Shuffled(expected=np.asarray(exp, dtype=float), levels=lv, n_trades=int(total), burn_in=int(burn),
                    thin=int(th), autocorr1=ac, tables=kept)


def table_stats(X: np.ndarray) -> dict:
    """A table of responders' margins: units, odors, the response rate (the share of its defined cells that respond),
    the breadth (the mean number of odors among the units that respond to one or more), the share of those units that
    respond to two or more, and the shared responders per pair (the sum over units of k (k - 1) / 2 over the number of
    pairs, k a unit's number of odors: what the margins alone fix of the pairs' co-responses)."""
    X = np.asarray(X, dtype=float)
    D = np.isfinite(X)
    k = np.nansum(X, axis=1)
    resp = k >= 1
    m = X.shape[1]
    npairs = m * (m - 1) / 2
    return dict(n_units=int(X.shape[0]), n_odors=int(m), n_cells=int(D.sum()),
                rate=float(np.nansum(X) / D.sum()) if D.any() else np.nan,
                breadth=float(k[resp].mean()) if resp.any() else np.nan,
                share_2plus=float(np.mean(k[resp] >= 2)) if resp.any() else np.nan,
                shared_per_pair=float(np.sum(k * (k - 1) / 2) / npairs) if npairs else np.nan)


# ---------------------------------------------------------------------------
# the level's error split into the margins' part and the rest

def margins_split(obs: np.ndarray, exp: np.ndarray, mu: np.ndarray, mu_exp: np.ndarray, unit: float) -> dict:
    """One row's level on who responds split by the margins, over the pairs both it and the flies define: 'level' L =
    mean(obs - mu) / unit (disco's signed level), 'margins' M = mean(exp - mu_exp) / unit (the same of the expected
    distances against the flies' mean expected distances), 'rest' R = L - M; beside, the raw means over those pairs
    ('level_raw', 'expected_raw', 'flies_raw', 'flies_expected_raw') and 'n_pairs'."""
    obs, exp, mu, mu_exp = (np.asarray(x, dtype=float) for x in (obs, exp, mu, mu_exp))
    ok = np.isfinite(obs) & np.isfinite(mu)
    if (ok & ~np.isfinite(exp)).any() or (ok & ~np.isfinite(mu_exp)).any():
        raise ValueError('the expected distances are undefined where the observed are defined')
    out = dict(n_pairs=int(ok.sum()))
    if not ok.any():
        return dict(out, level=np.nan, margins=np.nan, rest=np.nan, level_raw=np.nan, expected_raw=np.nan,
                    flies_raw=np.nan, flies_expected_raw=np.nan)
    L = float(np.mean(obs[ok] - mu[ok])) / unit
    M = float(np.mean(exp[ok] - mu_exp[ok])) / unit
    return dict(out, level=L, margins=M, rest=L - M, level_raw=float(np.mean(obs[ok])),
                expected_raw=float(np.mean(exp[ok])), flies_raw=float(np.mean(mu[ok])),
                flies_expected_raw=float(np.mean(mu_exp[ok])))


def setting_summary(rows: pd.DataFrame) -> dict:
    """A setting's mean over its wirings (rows with 'level', 'margins', 'rest', 'level_raw', 'expected_raw'): the
    means, mean(M L), mean(L^2), mean(M^2), and the margins' share mean(M L) / mean(L^2) (mean(M^2) / mean(L^2)
    beside)."""
    L, M = rows['level'].to_numpy(dtype=float), rows['margins'].to_numpy(dtype=float)
    l2, ml, m2 = float(np.mean(L ** 2)), float(np.mean(M * L)), float(np.mean(M ** 2))
    out = {c: float(rows[c].mean()) for c in ('level', 'margins', 'rest', 'level_raw', 'expected_raw', 'flies_raw',
                                             'flies_expected_raw') if c in rows.columns}
    out.update(ml=ml, l2=l2, m2=m2, share=ml / l2 if l2 > 0 else np.nan, share_squares=m2 / l2 if l2 > 0 else np.nan,
               n_wirings=int(len(rows)))
    return out


def breadths_class(summary: pd.DataFrame, identity_ok: bool = True) -> dict:
    """"The level is breadth's" at a reading from its settings' summaries (`setting_summary` rows: 'level_raw',
    'expected_raw', 'share'): the rho over the settings between the level and the level expected from the margins
    (BREADTHS_RHO or more) and the median share (BREADTHS_SHARE or more). No class where an identity failed."""
    x = summary.dropna(subset=['level_raw', 'expected_raw'])
    rho = E150._rho(x['level_raw'], x['expected_raw'])
    r = float(np.corrcoef(x['level_raw'], x['expected_raw'])[0, 1]) if len(x) > 2 else np.nan
    sh = x['share'].to_numpy(dtype=float)
    med = float(np.nanmedian(sh)) if np.isfinite(sh).any() else np.nan
    sq = x['share_squares'].to_numpy(dtype=float) if 'share_squares' in x.columns else np.array([np.nan])
    holds = bool(np.isfinite(rho) and np.isfinite(med) and rho >= BREADTHS_RHO and med >= BREADTHS_SHARE)
    cls = ("the level is breadth's" if holds else "the level is not breadth's") if identity_ok else \
        'no class (identity failed)'
    return dict(n_settings=int(len(x)), rho=rho, pearson=r, median_share=med,
                median_share_squares=float(np.nanmedian(sq)) if np.isfinite(sq).any() else np.nan,
                share_q25=float(np.nanpercentile(sh, 25)) if np.isfinite(sh).any() else np.nan,
                share_q75=float(np.nanpercentile(sh, 75)) if np.isfinite(sh).any() else np.nan,
                holds=holds if identity_ok else None, cls=cls)


# ---------------------------------------------------------------------------
# the responders: the saved runs read again and the flies' own

def reading_odors_of_parts(reading: str) -> List[str]:
    """The odors of a reading's saved parts in its reference's order (the order the saved pairs 'a|b' were made in:
    an odor is first in as many pairs as odors follow it), checked: the pairs of those odors are the saved sharing
    entries (in whatever order the table holds them)."""
    from kcq import population_fit as PF
    k = ('odors', reading)
    if k not in _C:
        t = P.table_of(reading)
        od = [str(o) for o in t.fly_parts['strength/rate'].columns]
        cols = [str(c) for c in t.fly_parts[WHO].columns]
        first = {o: 0 for o in od}
        for c in cols:
            a, _, _ = c.partition(P.PAIR_SEP)
            first[a] = first.get(a, 0) + 1
        order = sorted(od, key=lambda o: (-first[o], od.index(o)))
        if sorted(PF.odor_pairs(order)) != sorted(cols):
            raise RuntimeError(f"{reading}: the saved pairs are not the pairs of its odors")
        _C[k] = order
    return list(_C[k])


def saved_levels(reading: str, part: str = WHO) -> pd.Series:
    """Each saved row's level on a sharing part at a reading's 'all' (disco's `setting_levels`), with E149's picks at
    megamat from E152's part B's saved views beside (disco's `split_errors` reads them there; `setting_levels` reads
    E148's settings views only)."""
    lv = S.setting_levels(reading, part)
    rd = P.READINGS[reading]
    if rd.panel == 'megamat':
        t = G3.e149_tables().get(rd.stage)
        if t is not None:
            sel = t.rows.get_level_values('half') == 'all'
            x = t.model_parts[part][sel]
            e = pd.Series(x.mean(axis=1, skipna=True).to_numpy(), index=x.index.droplevel('half'), name=part)
            lv = pd.concat([lv, e[~e.index.isin(lv.index)]])
    return lv


def pair_series(X: np.ndarray, odors: Sequence[str]) -> pd.Series:
    """A table's cosine distances on who responds by pair label ('a|b' in `odors`' order)."""
    from kcq import population_fit as PF
    return pd.Series(PF.cosine_pairs(np.asarray(X, dtype=float)), index=PF.odor_pairs(list(odors)))


def _elock() -> dict:
    from kcq import stage_readings as R
    if 'elock' not in _C:
        _C['elock'] = R.require_lock()
    return _C['elock']


def _mega_cache():
    from experiments import E148_megamat_other_views as M
    if 'mcache' not in _C:
        _C['mcache'] = M._cache_of({st: 'all' for st in STEP2_STAGES})
    return _C['mcache']


def _heldout_cache(inp: str):
    """E150's reading of all the flies of a held-out input (E152's `_e150_caches`' first, as `read_heldout_parts`)."""
    k = ('hcache', inp)
    if k not in _C:
        caches, _ = P._e150_caches(inp)
        _C[k] = caches[0][1]
    return _C[k]


def megamat_runs(name: str) -> Dict[str, object]:
    """A saved setting's megamat runs on T (missing wirings left out): E143's settings by E143's `setting_runs`
    (E148's settings views), E145's cells by E145_score's `cell_loader`, E149's picks from E152's part B's
    `e149_pick_runs` where their held wirings are T."""
    from experiments import E136_stage_population_fit as F
    from experiments import E143_megamat_fly_sampling as E143m
    if name.startswith('E145_'):
        from experiments import E145_score as Sc
        load = Sc.cell_loader(name.split('_', 1)[1])
        return {w: r for w in T_WIRINGS for r in [load(F.ReadPoint(name, 'megamat', w, None))] if r is not None}
    if name.startswith('E149_'):
        pick = name.split('_', 1)[1]
        rec = ((B.load_tables().get('E149') or {}).get('picks') or {}).get(pick)
        if rec is None:
            return {}
        ws = list(rec.get('megamat_held') or rec['read_wirings'])
        if not set(T_WIRINGS) <= set(ws):
            return {}
        runs = B.e149_pick_runs(pick, rec)
        return {w: runs[w] for w in T_WIRINGS if w in runs}
    return E143m.setting_runs(E143m.SETTING_BY_NAME[name], 'megamat', T_WIRINGS)


def read_megamat(run, wiring: str) -> Dict[str, object]:
    """A run read at megamat's boutons, claws and somata as E148's settings views read it ('all': the curve, noise and
    criterion of all the stage's flies, E136's seed index of the wiring): {reading: Population}."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    rd = R.read_run(run, stages=list(STEP2_STAGES), lock=_elock(), flies=_mega_cache(), seed_index=F.seed_index(wiring))
    out = {}
    for st in STEP2_STAGES:
        k = (st, 'megamat', 'on')
        if k not in rd.populations:
            raise RuntimeError(f'{wiring}: {st} not read ({rd.skipped})')
        out[f'megamat/{st}'] = rd.populations[k]
    return out


def read_heldout(run, wiring: str, inp: str) -> Dict[str, object]:
    """A run read at a held-out input's somata as E152's `read_heldout_parts` reads its 'all' rows: validation2's set
    k as scored (all 20 flies' curve), sets i and j by their own flies, the mixtures and the APL16 panel by all their
    flies: {reading: Population}."""
    from experiments import E136_stage_population_fit as F
    from experiments import E151_validation2_other_flies as E151
    from kcq import stage_readings as R
    if inp == 'validation2':
        return {f'validation2/{s}': E151.read_population(run, wiring, E151._fly_cache(
            None if s == 'k' else tuple(E151.set_flies(s)))) for s in ('k', 'i', 'j')}
    rd = R.read_run(run, stages=['kc_soma'], lock=E151._e134_lock(), flies=_heldout_cache(inp),
                    seed_index=F.seed_index(wiring))
    out = {}
    for reading in P.HELDOUT_INPUTS[inp]:
        st, pan, cond = P.READINGS[reading].key.split('/')
        pop = rd.populations.get((st, pan, cond))
        if pop is None:
            raise RuntimeError(f'{wiring}: {reading} not read ({rd.skipped})')
        out[reading] = pop
    return out


def setting_tables(name: str, readings: Sequence[str] = STEP2_READINGS) -> Dict[Tuple[str, str], np.ndarray]:
    """A saved setting's tables of responders on T at `readings`, on each reading's odors: {(reading, wiring):
    units x odors}."""
    out = {}
    want = set(readings)
    odors = {r: reading_odors_of_parts(r) for r in readings}
    if want & set(STEP2_MEGAMAT):
        for w, run in megamat_runs(name).items():
            for r, pop in read_megamat(run, w).items():
                if r in want:
                    out[(r, w)] = pop.responds.reindex(columns=odors[r]).to_numpy(dtype=float)
    for inp in INPUTS:
        rs = [r for r in readings if INPUT_OF.get(r) == inp]
        if not rs:
            continue
        for w, run in P._setting_runs(name, inp, T_WIRINGS).items():
            for r, pop in read_heldout(run, w, inp).items():
                if r in rs:
                    out[(r, w)] = pop.responds.reindex(columns=odors[r]).to_numpy(dtype=float)
    return out


def fly_tables(reading: str) -> Dict[str, np.ndarray]:
    """A reading's flies' tables of responders on its odors, in its saved flies' order: megamat's stages and the
    held-out panels from E134's `fly_side_read` (the populations the references were built from), validation2's sets
    from E151's fly populations."""
    from experiments import E134_population_baseline as Bp
    from experiments import E148_megamat_other_views as M
    from experiments import E151_validation2_other_flies as E151
    rd = P.READINGS[reading]
    if rd.panel == 'megamat':
        fp, _ = Bp.fly_side_read(M.stage_flies(rd.stage))
    elif rd.panel == 'validation2':
        pops = E151._fly_pops()
        fp = [pops[n] for n in E151.set_flies(reading.split('/')[1])]
    else:
        fp, _ = Bp.fly_side_read(E150.panel_population(rd.key))
    by = {str(f.name): f for f in fp}
    od = reading_odors_of_parts(reading)
    t = P.table_of(reading)
    return {f: by[str(f)].responds.reindex(columns=od).to_numpy(dtype=float) for f in t.flies}


# ---------------------------------------------------------------------------
# step 2: the shuffles, resumable per setting

def _config() -> str:
    return json.dumps(dict(version=CONFIG_VERSION, n=N_SHUFFLES, seed=SHUFFLE_SEED, burn=BURN_PER_ODOR,
                           thin=THIN_PER_ODOR), sort_keys=True)


def _shuffle_rows(reading: str, kind: str, name: str, wiring: str, X: np.ndarray) -> Tuple[dict, pd.DataFrame]:
    from kcq import population_fit as PF
    od = reading_odors_of_parts(reading)
    pairs = PF.odor_pairs(od)
    seed = table_seed(reading, name, wiring) if kind == 'setting' else table_seed(reading, name)
    sh = margin_shuffle(X, seed=seed)
    obs = PF.cosine_pairs(X)
    meta = dict(reading=reading, kind=kind, name=name, wiring=wiring, seed=seed, n_shuffles=len(sh.levels),
                n_trades=sh.n_trades, burn_in=sh.burn_in, thin=sh.thin, autocorr1=sh.autocorr1,
                shuffled_sd=float(np.nanstd(sh.levels)), level_all=level_of(X), expected_all=sh.level,
                margins_kept=True, config=_config(), **table_stats(X))
    long = pd.DataFrame(dict(reading=reading, kind=kind, name=name, wiring=wiring, pair=pairs, observed=obs,
                             expected=sh.expected))
    return meta, long


def _chunk_paths(label: str) -> Tuple[Path, Path]:
    d = S.local_dir('step2_chunks')
    s = label.replace(':', '__').replace('/', '_')
    return d / f'{s}__tables.parquet', d / f'{s}__pairs.parquet'


def _write_parquet(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_name(f'.{path.name}.{S._host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def _chunk_done(label: str) -> bool:
    pt, pp = _chunk_paths(label)
    if not (pt.exists() and pp.exists()):
        return False
    t = pd.read_parquet(pt, columns=['config'])
    return bool(len(t) and set(t['config']) == {_config()})


def setting_job(name: str, readings: Sequence[str] = STEP2_READINGS) -> dict:
    """One saved setting's step 2 (its runs read again, every table shuffled), kept in outputs/.../step2_chunks/."""
    if _chunk_done(name):
        return dict(name=name, status='saved before')
    t0 = time.time()
    tabs = setting_tables(name, readings)
    metas, longs = [], []
    for (r, w), X in sorted(tabs.items()):
        m, lg = _shuffle_rows(r, 'setting', name, w, X)
        metas.append(m)
        longs.append(lg)
    pt, pp = _chunk_paths(name)
    if metas:
        _write_parquet(pd.DataFrame(metas), pt)
        _write_parquet(pd.concat(longs, ignore_index=True), pp)
    return dict(name=name, status='read', tables=len(metas), seconds=round(time.time() - t0, 1))


def flies_job(readings: Sequence[str] = STEP2_READINGS) -> dict:
    """Every reading's flies shuffled, kept in outputs/.../step2_chunks/ ('flies')."""
    if _chunk_done('flies'):
        return dict(name='flies', status='saved before')
    t0 = time.time()
    metas, longs = [], []
    for r in readings:
        for f, X in fly_tables(r).items():
            m, lg = _shuffle_rows(r, 'fly', str(f), '', X)
            metas.append(m)
            longs.append(lg)
    pt, pp = _chunk_paths('flies')
    _write_parquet(pd.DataFrame(metas), pt)
    _write_parquet(pd.concat(longs, ignore_index=True), pp)
    return dict(name='flies', status='read', tables=len(metas), seconds=round(time.time() - t0, 1))


def step2_shuffles(jobs: int = 1, names: Sequence[str] = SETTINGS, readings: Sequence[str] = STEP2_READINGS,
                   log=print) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 2's tables of responders shuffled (the flies' and every setting's on T): (tables, pairs), the tables' rows
    one per table (its margins and the chain's diagnostics) and the pairs' rows one per table and pair (observed and
    expected distances)."""
    log(json.dumps(flies_job(readings)))
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            for r in pool.imap_unordered(setting_job, list(names)):
                log(json.dumps(r))
    else:
        for n in names:
            log(json.dumps(setting_job(n, readings)))
    tabs, pairs = [], []
    for label in ['flies'] + list(names):
        pt, pp = _chunk_paths(label)
        if pt.exists():
            tabs.append(pd.read_parquet(pt))
            pairs.append(pd.read_parquet(pp))
    return pd.concat(tabs, ignore_index=True), pd.concat(pairs, ignore_index=True)


# ---------------------------------------------------------------------------
# step 2: the tables

def _fly_side(reading: str, pairs: pd.DataFrame) -> dict:
    """A reading's flies: the saved parts (flies x pairs), their mean, the one-fly unit, and the flies' observed and
    expected distances from the shuffles (flies x pairs, the saved order)."""
    from kcq import population_fit as PF
    t = P.table_of(reading)
    cols = [str(c) for c in t.fly_parts[WHO].columns]
    F = t.fly_parts[WHO].to_numpy(dtype=float)
    x = pairs[(pairs['reading'] == reading) & (pairs['kind'] == 'fly')]
    obs = x.pivot(index='name', columns='pair', values='observed').reindex(index=[str(f) for f in t.flies],
                                                                           columns=cols)
    exp = x.pivot(index='name', columns='pair', values='expected').reindex(index=obs.index, columns=cols)
    FE = exp.to_numpy(dtype=float)
    return dict(t=t, cols=cols, F=F, mu=PF._nanmean_rows(F), unit=PF._one_fly_unit(F), FO=obs.to_numpy(dtype=float),
                FE=FE, mu_exp=PF._nanmean_rows(FE), flies=[str(f) for f in t.flies])


def _role(reading: str) -> str:
    if reading in STEP2_MEGAMAT:
        return 'megamat stage'
    return 'held out' if reading in STEP2_HELDOUT else 'beside'


def step2_tables(tables: pd.DataFrame, pairs: pd.DataFrame, readings: Sequence[str] = STEP2_READINGS
                 ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """Step 2's tables from the shuffles: (levels, margins, flies, per reading the class "the level is breadth's" and
    the identities). levels: per setting, reading and wiring (and the setting's mean over T, wiring 'mean_T') the
    level, the level expected from the margins, the level's error L with its margins' part M and rest R, the margins,
    the chain's diagnostics and the identities (disco's `setting_levels` and split); flies: per fly the same against
    the other flies; margins: the class per reading, the rho across panels, the flies' levels against their response
    rates and breadths, and the part on how strongly (described)."""
    from kcq import population_fit as PF
    lv_rows, fl_rows, mg_rows, by_reading = [], [], [], {}
    sums: Dict[str, pd.DataFrame] = {}
    for r in readings:
        fs = _fly_side(r, pairs)
        # the flies' own levels against the saved parts and disco's
        dflies = S.fly_levels(r, WHO)
        fsp = S.fly_split(r)
        fsplit = fsp[fsp['part'] == WHO].set_index('fly')['level']
        fsplit_how = fsp[fsp['part'] == HOW].set_index('fly')['level']
        others = fs['F'] - PF._loo_diffs(fs['F'])
        others_e = fs['FE'] - PF._loo_diffs(fs['FE'])
        tm = tables[(tables['reading'] == r) & (tables['kind'] == 'fly')].set_index('name')
        fly_id = []
        for i, f in enumerate(fs['flies']):
            sp = margins_split(fs['F'][i], fs['FE'][i], others[i], others_e[i], fs['unit'])
            lvl = float(np.nanmean(fs['FO'][i]))
            m = tm.loc[f]
            d_saved = float(np.nanmax(np.abs(fs['FO'][i] - fs['F'][i]))) if np.isfinite(fs['F'][i]).any() else np.nan
            fly_id += [abs(lvl - float(dflies.loc[f])), d_saved, abs(sp['level'] - float(fsplit.loc[f]))]
            fl_rows.append(dict(key=G3._key('fly', r, f), reading=r, role=_role(r), fly=f, n_units=m['n_units'],
                                n_odors=m['n_odors'], rate=m['rate'], breadth=m['breadth'],
                                share_2plus=m['share_2plus'], shared_per_pair=m['shared_per_pair'], level=lvl,
                                level_expected=float(np.nanmean(fs['FE'][i])),
                                level_beyond=lvl - float(np.nanmean(fs['FE'][i])),
                                level_vs_others=sp['level'], margins_vs_others=sp['margins'],
                                rest_vs_others=sp['rest'],
                                share_vs_others=(sp['margins'] / sp['level'])
                                if np.isfinite(sp['level']) and sp['level'] != 0 else np.nan,
                                how_strongly_level_vs_others=float(fsplit_how.loc[f]) if f in fsplit_how.index
                                else np.nan,
                                disco_fly_level=float(dflies.loc[f]), disco_fly_split_level=float(fsplit.loc[f]),
                                autocorr1=m['autocorr1'], shuffled_sd=m['shuffled_sd'], seed=m['seed']))
        # every setting's rows
        sp_disco = S.split_errors(r, list(P.reading_odors(r)), 'all')
        dlev = saved_levels(r, WHO)
        x = pairs[(pairs['reading'] == r) & (pairs['kind'] == 'setting')]
        tm = tables[(tables['reading'] == r) & (tables['kind'] == 'setting')].set_index(['name', 'wiring'])
        per = []
        set_id = []
        for (nm, w), g in x.groupby(['name', 'wiring'], sort=False):
            g = g.set_index('pair').reindex(fs['cols'])
            sp = margins_split(g['observed'].to_numpy(), g['expected'].to_numpy(), fs['mu'], fs['mu_exp'],
                               fs['unit'])
            m = tm.loc[(nm, w)]
            lvl_all = float(np.nanmean(g['observed'].to_numpy()))
            dl = float(dlev.loc[(nm, w)]) if (nm, w) in dlev.index else np.nan
            ds = float(sp_disco.loc[(nm, w), f'{WHO}:level']) if (nm, w) in sp_disco.index else np.nan
            dh = float(sp_disco.loc[(nm, w), f'{HOW}:level']) if (nm, w) in sp_disco.index else np.nan
            # a row with no saved value fails its identity
            set_id += [abs(lvl_all - dl) if np.isfinite(dl) else np.inf,
                       abs(sp['level'] - ds) if np.isfinite(ds) or not np.isfinite(sp['level']) else np.inf]
            row = dict(key=G3._key('level', r, nm, w), reading=r, role=_role(r), name=nm, wiring=w,
                       n_units=m['n_units'], n_odors=m['n_odors'], rate=m['rate'], breadth=m['breadth'],
                       share_2plus=m['share_2plus'], shared_per_pair=m['shared_per_pair'], level_all=lvl_all,
                       level_expected_all=m['expected_all'], level_beyond_all=lvl_all - m['expected_all'], **sp,
                       level_sq=sp['level'] ** 2, margins_times_level=sp['margins'] * sp['level'],
                       how_strongly_level=dh, disco_level=dl, disco_split_level=ds,
                       diff_level=abs(lvl_all - dl), diff_split_level=abs(sp['level'] - ds),
                       autocorr1=m['autocorr1'], shuffled_sd=m['shuffled_sd'], seed=m['seed'],
                       n_shuffles=m['n_shuffles'], n_trades=m['n_trades'])
            per.append(row)
        lv_rows += per
        df = pd.DataFrame(per)
        summ = []
        for nm in [n for n in SETTINGS if n in set(df['name'])] if len(df) else []:
            g = df[df['name'] == nm]
            if sorted(g['wiring']) != sorted(T_WIRINGS):
                continue
            s = setting_summary(g)
            s['how_strongly_level'] = float(g['how_strongly_level'].mean())
            summ.append(dict(name=nm, **s))
            lv_rows.append(dict(key=G3._key('level', r, nm, 'mean_T'), reading=r, role=_role(r), name=nm,
                                wiring='mean_T', **{k: v for k, v in s.items() if k not in ('ml', 'l2', 'm2')},
                                margins_times_level=s['ml'], level_sq=s['l2'], margins_sq=s['m2'],
                                rate=float(g['rate'].mean()), breadth=float(g['breadth'].mean()),
                                level_all=float(g['level_all'].mean()),
                                level_expected_all=float(g['level_expected_all'].mean()),
                                autocorr1=float(g['autocorr1'].mean())))
        sm = pd.DataFrame(summ).set_index('name') if summ else pd.DataFrame()
        sums[r] = sm
        id_set = float(np.nanmax(set_id)) if set_id else np.nan
        id_fly = float(np.nanmax(fly_id)) if fly_id else np.nan
        ok = bool(np.isfinite(id_set) and id_set <= IDENTITY_TOL and
                  (not np.isfinite(id_fly) or id_fly <= IDENTITY_TOL))
        cls = breadths_class(sm.reset_index(), ok) if len(sm) else dict(n_settings=0, cls='no settings', holds=None)
        missing = [n for n in SETTINGS if not len(sm) or n not in sm.index]
        by_reading[r] = dict(role=_role(r), identity_settings_max_abs_diff=id_set, identity_flies_max_abs_diff=id_fly,
                             identity_ok=ok, settings_without_four_t_wirings=missing, **cls)
        mg_rows.append(dict(key=G3._key('class', r), kind='class', reading=r, role=_role(r), **cls,
                            identity_ok=ok, identity_settings_max_abs_diff=id_set,
                            identity_flies_max_abs_diff=id_fly))
        # the flies' levels against their response rates and breadths
        fd = pd.DataFrame([x for x in fl_rows if x['reading'] == r])
        for q in ('level', 'level_expected', 'level_beyond', 'level_vs_others'):
            for vs in ('rate', 'breadth'):
                a, b = fd[q].to_numpy(dtype=float), fd[vs].to_numpy(dtype=float)
                mg_rows.append(dict(key=G3._key('flies', r, q, vs), kind='across_flies', reading=r, role=_role(r),
                                    quantity=q, against=vs, n=int(len(fd)), rho=E150._rho(a, b),
                                    pearson=float(np.corrcoef(a, b)[0, 1]) if len(fd) > 2 and np.std(a) > 0 and
                                    np.std(b) > 0 else np.nan))
        # the part on how strongly, described
        if len(sm):
            mg_rows.append(dict(key=G3._key('how_strongly', r), kind='how_strongly', reading=r, role=_role(r),
                                n=int(len(sm)), rho_with_who_level=E150._rho(sm['how_strongly_level'], sm['level']),
                                rho_with_who_margins=E150._rho(sm['how_strongly_level'], sm['margins']),
                                median_how_strongly_level=float(sm['how_strongly_level'].median()),
                                median_who_level=float(sm['level'].median())))
    # across panels: the rho over the settings between the readings' levels
    rs = [r for r in readings if len(sums.get(r, []))]
    for i, ra in enumerate(rs):
        for rb in rs[i + 1:]:
            j = sums[ra].index.intersection(sums[rb].index)
            for q in ('level', 'margins', 'rest'):
                mg_rows.append(dict(key=G3._key('panels', ra, rb, q), kind='across_panels', reading=ra, reading_b=rb,
                                    role=('held out' if {ra, rb} <= set((MEGAMAT_SOMA,) + STEP2_HELDOUT)
                                          else 'beside'),
                                    quantity=q, n=int(len(j)), rho=E150._rho(sums[ra].loc[j, q], sums[rb].loc[j, q])))
    return pd.DataFrame(lv_rows), pd.DataFrame(mg_rows), pd.DataFrame(fl_rows), by_reading


def outcome_e(by_reading: Mapping[str, dict]) -> Tuple[List[str], str]:
    """(e): the level is breadth's at megamat's somata and at two or more held-out soma readings."""
    def word(r):
        c = by_reading.get(r) or {}
        rho, med = c.get('rho'), c.get('median_share')
        f = (lambda v: 'nan' if v is None or not np.isfinite(v) else f'{v:.2f}')
        return f"{r} {c.get('cls', 'not read')} (rho {f(rho)}, median share {f(med)})"
    m = (by_reading.get(MEGAMAT_SOMA) or {}).get('holds')
    held = [(by_reading.get(r) or {}).get('holds') for r in STEP2_HELDOUT]
    n_true, n_none = sum(h is True for h in held), sum(h is None for h in held)
    text = '; '.join(word(r) for r in (MEGAMAT_SOMA,) + STEP2_HELDOUT)
    if m is True and n_true >= 2:
        return ['e'], f"(e) holds: {text}."
    if m is False or n_true + n_none < 2:
        return [], f"(e) does not hold: {text}."
    return [], f"(e) undecided (an identity failed or a reading is missing): {text}."


# ---------------------------------------------------------------------------
# step 5: errors on weighted references with the split kept

SPLIT_COLUMNS: Tuple[str, ...] = ('strength', 'sharing', 'breadth', 'level', 'pattern')


def gate_columns(gates: Sequence[str]) -> Tuple[str, ...]:
    """The columns the gates read (disco's `gate_views`), in SPLIT_COLUMNS' order."""
    want = {c for g in gates for c in S.gate_views(g)}
    return tuple(c for c in SPLIT_COLUMNS if c in want)


def draw_columns(t: 'P.Table', model_parts: Mapping[str, pd.DataFrame], W: np.ndarray, columns: Sequence[str],
                 chunk: int = DRAW_CHUNK) -> Dict[str, np.ndarray]:
    """Draws x rows per column of `columns` ('strength', 'sharing', 'breadth', 'level', 'pattern'): each model row
    against each row of `W` (draws x the table's flies: fly weights) on the whole panel, as disco's `part_split` reads
    it (E152's `part_view` with `whole`: strength and sharing restricted in 'own' mode, breadth's bins as they are;
    each part's error over its one-fly unit of all the flies; the split of each sharing part (disco's `split_terms`:
    its signed level the mean of row minus mean, its pattern the root of the variance, NaN with fewer than two
    entries); 'level' and 'pattern' the root mean square over the two sharing parts). E153's `draw_errors` with the
    split kept."""
    from kcq import population_fit as PF
    W = np.atleast_2d(np.asarray(W, dtype=float))
    nrows = len(next(iter(model_parts.values())))
    need = set(columns)
    qs = []
    for q in model_parts:
        if q not in t.fly_parts:
            continue
        if q.startswith('strength/') and 'strength' in need:
            qs.append(q)
        elif q.startswith('sharing/') and need & {'sharing', 'level', 'pattern'}:
            qs.append(q)
        elif q.startswith('breadth/') and 'breadth' in need:
            qs.append(q)
    err2: Dict[str, np.ndarray] = {}
    lev: Dict[str, np.ndarray] = {}
    pat: Dict[str, np.ndarray] = {}
    for q in qs:
        if q.startswith(('strength/', 'sharing/')):
            F = P.restrict(t.fly_parts[q], q, t.odors, 'own')
            M = P.restrict(model_parts[q], q, t.odors, 'own').reindex(columns=F.columns)
        else:
            F = t.fly_parts[q].astype(float)
            M = model_parts[q].astype(float).reindex(columns=F.columns)
        A = F.to_numpy(dtype=float)
        unit = PF._one_fly_unit(A)
        fin = np.isfinite(A)
        Mx = M.to_numpy(dtype=float)
        e = np.full((len(W), nrows), np.nan)
        lv = np.full((len(W), nrows), np.nan)
        pt = np.full((len(W), nrows), np.nan)
        for s in range(0, len(W), chunk):
            w = W[s:s + chunk]
            with np.errstate(invalid='ignore', divide='ignore'):
                mu = (w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float))
            D = Mx[None, :, :] - mu[:, None, :]
            ok = np.isfinite(D)
            n = ok.sum(axis=2)
            D0 = np.where(ok, D, 0.0)
            with np.errstate(invalid='ignore', divide='ignore'):
                rms = np.sqrt((D0 ** 2).sum(axis=2) / np.maximum(n, 1))
                e[s:s + chunk] = np.where(n > 0, rms, np.nan) / unit
                if q.startswith('sharing/'):
                    m1 = D0.sum(axis=2) / np.maximum(n, 1)
                    var = np.where(ok, (D - m1[:, :, None]) ** 2, 0.0).sum(axis=2) / np.maximum(n, 1)
                    lv[s:s + chunk] = np.where(n >= 2, m1, np.nan) / unit
                    pt[s:s + chunk] = np.where(n >= 2, np.sqrt(var), np.nan) / unit
        err2[q] = e ** 2
        if q.startswith('sharing/'):
            lev[q], pat[q] = lv ** 2, pt ** 2
    out = {}
    for c in columns:
        if c in ('strength', 'sharing', 'breadth'):
            sq = [err2[q] for q in qs if q.startswith(f'{c}/')]
        else:
            sq = list((lev if c == 'level' else pat).values())
        if not sq:
            raise KeyError(f'no {c} parts in the table')
        out[c] = np.sqrt(np.mean(sq, axis=0))
    return out


def gate_of_columns(cols: Mapping[str, np.ndarray], gate: str) -> np.ndarray:
    """A gate's error from `draw_columns`' arrays: the root mean square of the gate's columns."""
    return np.sqrt(np.mean([cols[c] ** 2 for c in S.gate_views(gate)], axis=0))


def megamat_draws(half: str, names: Sequence[str], gates: Sequence[str] = GATES, n_boot: int = N_BOOT,
                  seed: int = BOOT_SEED, identity: bool = False, tables=None) -> Dict[str, np.ndarray]:
    """Per gate, draws x names: megamat's stage error under the gate against resamples of half 'a' or 'b' of E136's
    split, E153's `megamat_draw_values` (the same generator and draws; each stage read once on the half's own reading,
    the resample's mean the reference, in all the flies' units; the stage error the root mean square over the four
    stages, then the mean over T) with every gate read from one pass (`draw_columns`). `identity`: one row, the half
    itself (disco's `megamat_stage_error`)."""
    rng = np.random.default_rng(seed + sum(ord(c) for c in E153m.MEGAMAT_PANEL))
    cols_needed = gate_columns(gates)
    per = {g: [] for g in gates}
    for st in S.STAGES:
        idx = G3._split(st)[half]
        lab = P.sub_name(idx)
        tabs = (tables or {}).get(st) if tables is not None else E153m.megamat_tables(st)
        d = np.asarray([list(idx)]) if identity else E153m.half_draws(idx, rng, n_boot)
        frames = {g: [] for g in gates}
        seen = set()
        for t in tabs:
            mp = E153m._rows_of(t, lab, None, T_WIRINGS)
            ix = next(iter(mp.values())).index
            keep = [i for i, k in enumerate(ix) if k not in seen]
            if not keep:
                continue
            mp = {q: df.iloc[keep] for q, df in mp.items()}
            W = E153m.boot_weights(len(t.flies), d)
            cols = draw_columns(t, mp, W, cols_needed)
            mi = pd.MultiIndex.from_tuples(list(mp[next(iter(mp))].index))
            for g in gates:
                frames[g].append(pd.DataFrame(gate_of_columns(cols, g), columns=mi))
            seen.update(mp[next(iter(mp))].index)
        for g in gates:
            per[g].append(pd.concat(frames[g], axis=1))
    out = {}
    for g in gates:
        cols = per[g][0].columns
        for x in per[g][1:]:
            cols = cols.intersection(x.columns, sort=False)
        E = np.sqrt(np.mean([x[cols].to_numpy() ** 2 for x in per[g]], axis=0))
        out[g] = E153m._values_of(pd.DataFrame(E, columns=cols), names)
    return out


def heldout_draws(reading: str, names: Sequence[str], kind: str, gates: Sequence[str] = GATES, n_boot: int = N_BOOT,
                  seed: int = BOOT_SEED, identity: bool = False) -> Dict[str, np.ndarray]:
    """Per gate, draws x names: a held-out reading's values under the gate (the mean over T), E153's
    `heldout_draw_values` with disco's gates: 'resamples' (E150's: n_boot resamples of all the panel's flies, read
    once, the generator seeded per panel; `draw_columns`) or 'halves' (every half of every split of its flies, each by
    its own reading; disco's `gate_errors`). `identity`: one row, all the flies."""
    t = P.heldout_table(reading)
    key = P.READINGS[reading].key
    if kind == 'halves' and not identity:
        out = {g: [] for g in gates}
        for h in E150.key_subsets(key, len(t.flies)):
            for g in gates:
                e = S.gate_errors(reading, P.reading_odors(reading), P.sub_name(h), g)
                out[g].append(G3._setting_values_of(e, names).to_numpy(dtype=float))
        return {g: np.vstack(v) for g, v in out.items()}
    n = len(t.flies)
    if identity:
        d = np.arange(n)[None, :]
    else:
        pan = E150.panel_of(f'{key}|strength')
        d = np.random.default_rng(seed + sum(ord(c) for c in pan)).integers(0, n, size=(n_boot, n))
    mp = E153m._rows_of(t, P.HALF_ALL, None, T_WIRINGS)
    cols = draw_columns(t, mp, E153m.boot_weights(n, d), gate_columns(gates))
    mi = pd.MultiIndex.from_tuples(list(mp[next(iter(mp))].index))
    return {g: E153m._values_of(pd.DataFrame(gate_of_columns(cols, g), columns=mi), names) for g in gates}


# ---------------------------------------------------------------------------
# step 5: the classes, the picks, the agreement and what a hold carries

def gate_classes(no_class: Sequence[str] = ()) -> pd.DataFrame:
    """Every record under every gate of GATES, read once: disco's `step3_classes` (disco's `classes` with the adopted
    gate's values beside; 'no class' for a record whose identity failed in step 0), so that the picks and what a hold
    carries read the classes that step 3 writes."""
    return S.step3_classes(no_class)


def step5_picks(values: Mapping[str, 'B.Values'], classes_rows: pd.DataFrame,
                megamat: Optional[Mapping[Tuple[str, str], pd.Series]] = None,
                gates: Sequence[str] = GATES) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Megamat's pick under each gate against each half, its class, "found again" and its places at the held-out
    somata: E153's `step4` with disco's module and gates."""
    return E153m.step4(values, classes_rows, megamat, gates=gates, mod=S)


def _agree_row(key, kind, g, half, sname, ra, rb, kinds, a, role, same_panel=False) -> dict:
    read_once = g in READ_ONCE_GATES
    return dict(key=key, kind=kind, gate=g, gate_name=S.GATE_NAMES[g], half=half, set=sname, reading_a=ra,
                reading=rb, role=role, draws_a=kinds[0], draws_b=kinds[1], same_panel=same_panel, **a,
                read_once=read_once, wording=S.wording(a['agreement'], g) if a.get('agreement') else '')


def _read_once(full_a, full_b) -> dict:
    fa, fb = np.asarray(full_a, dtype=float), np.asarray(full_b, dtype=float)
    return dict(rho=E150._rho(fa, fb), median=np.nan, share_above=np.nan, share_below=np.nan, n_draws=0,
                n=int((np.isfinite(fa) & np.isfinite(fb)).sum()), agreement=None)


def step5_agreement(halves_readings: Sequence[str], n_boot: int = N_BOOT, gates: Sequence[str] = GATES,
                    log=None, megamat_fn=None, heldout_fn=None) -> pd.DataFrame:
    """The agreement by E150's rule (E153's `agreement`) under each gate, over the nine and over the 27: megamat's
    order (per half) against each held-out reading's ('megamat'), and every pair of held-out readings ('heldout').
    A gate of READ_ONCE_GATES gets the rho against all the flies only. `megamat_fn` and `heldout_fn` (default
    `megamat_draws`, `heldout_draws`) are where the tests plant theirs."""
    megamat_fn = megamat_draws if megamat_fn is None else megamat_fn
    heldout_fn = heldout_draws if heldout_fn is None else heldout_fn
    names = list(SETS['all'])
    drawn = [g for g in gates if g not in READ_ONCE_GATES]
    t0 = time.time()
    held = {}
    for r in HELDOUT_READINGS:
        kind = 'halves' if r in halves_readings else 'resamples'
        full = heldout_fn(r, names, kind, gates=list(gates), identity=True)
        dr = heldout_fn(r, names, kind, gates=drawn, n_boot=n_boot) if drawn else {}
        held[r] = ({g: pd.Series(full[g][0], index=names) for g in gates}, dr, kind)
    if log is not None:
        log(f'E154 step 5: held-out draws, {time.time() - t0:.0f} s')
    mega = {}
    for h in HALVES:
        full = megamat_fn(h, names, gates=list(gates), identity=True)
        dr = megamat_fn(h, names, gates=drawn, n_boot=n_boot) if drawn else {}
        mega[h] = ({g: pd.Series(full[g][0], index=names) for g in gates}, dr)
    if log is not None:
        log(f'E154 step 5: megamat draws, {time.time() - t0:.0f} s')
    rows = []
    for g in gates:
        for sname, ns in SETS.items():
            j = [names.index(n) for n in ns]
            for h in HALVES:
                mfull, mdr = mega[h][0][g], mega[h][1].get(g)
                for r in HELDOUT_READINGS:
                    full, dr, kind = held[r][0][g], held[r][1].get(g), held[r][2]
                    if g in READ_ONCE_GATES:
                        a = _read_once(mfull[list(ns)], full[list(ns)])
                    else:
                        a = E153m.agreement(mfull[list(ns)].to_numpy(), full[list(ns)].to_numpy(), mdr[:, j],
                                            dr[:, j], ('resamples', kind))
                    rows.append(_agree_row(G3._key('agree', g, h, sname, 'megamat', r), 'megamat', g, h, sname,
                                           'megamat', r, ('resamples of the half', kind), a,
                                           'held out' if r in HOLDS_READINGS else 'beside'))
            for i, ra in enumerate(HELDOUT_READINGS):
                for rb in HELDOUT_READINGS[i + 1:]:
                    fa, da, ka = held[ra][0][g], held[ra][1].get(g), held[ra][2]
                    fb, db, kb = held[rb][0][g], held[rb][1].get(g), held[rb][2]
                    if g in READ_ONCE_GATES:
                        a = _read_once(fa[list(ns)], fb[list(ns)])
                    else:
                        a = E153m.agreement(fa[list(ns)].to_numpy(), fb[list(ns)].to_numpy(), da[:, j], db[:, j],
                                            (ka, kb))
                    same = E150.panel_of(f'{P.READINGS[ra].key}|x') == E150.panel_of(f'{P.READINGS[rb].key}|x')
                    rows.append(_agree_row(G3._key('agree', g, sname, ra, rb), 'heldout', g, '', sname, ra, rb,
                                           (ka, kb), a, 'held out' if {ra, rb} <= set(HOLDS_READINGS) else 'beside',
                                           same))
    return pd.DataFrame(rows)


def no_rise_highest(values: Mapping[str, 'B.Values'], gates: Sequence[str] = GATES,
                    megamat_soma: Optional[Mapping[str, Mapping[str, pd.Series]]] = None) -> Dict[str, dict]:
    """Per gate, at every soma reading, whether the three settings without a rise of the inhibition among KCs (F, B
    and G) are the three highest of the nine (the mean over T against all the flies; megamat's somata the stage's
    error under the gate, against all its flies and, beside, each half). `megamat_soma` (gate -> {'all', 'a', 'b'}
    -> values over the nine) is where the tests plant theirs."""
    out = {}
    for g in gates:
        per = {}
        if megamat_soma is not None:
            ms = megamat_soma[g]
        else:
            od = list(P.reading_odors(MEGAMAT_SOMA))
            ms = {h: G3._setting_values_of(S.gate_errors(MEGAMAT_SOMA, od, hh, g), list(NINE))
                  for h, hh in (('all', 'all'), ('a', 'e136_a'), ('b', 'e136_b'))}
        readings = [(f'{MEGAMAT_SOMA}|{h}', ms[h]) for h in ('all', 'a', 'b')]
        readings += [(r, E153m._mean_over(values[g].panels.get(r) or {}, list(NINE))) for r in HELDOUT_READINGS]
        for r, v in readings:
            v = pd.Series({n: float(v.get(n, np.nan)) for n in NINE})
            ok = v.dropna()
            top = list(ok.sort_values(ascending=False, kind='stable').index[:3]) if len(ok) == len(NINE) else []
            per[r] = dict(top3=top, no_rise_highest=(set(top) == set(NO_RISE)) if top else None,
                          order_high_to_low=list(ok.sort_values(ascending=False, kind='stable').index))
        soma = [f'{MEGAMAT_SOMA}|all'] + list(HELDOUT_READINGS)
        vals = [per[r]['no_rise_highest'] for r in soma]
        out[g] = dict(readings=per, at_every_soma_reading=(all(v is True for v in vals) if all(
            v is not None for v in vals) else None), soma_readings=soma)
    return out


def outcome_h(rec: Mapping[str, dict], agree: pd.DataFrame, no_rise: Mapping[str, dict],
              gate: str = OUTCOME_GATE) -> Tuple[List[str], str]:
    """(h): under `gate` megamat agrees over the nine with each of the four held-out readings against both halves, and
    megamat's pick is found again against both halves; the settings without a rise of the inhibition among KCs
    described beside."""
    x = agree[(agree['kind'] == 'megamat') & (agree['gate'] == gate) & (agree['set'] == 'nine') &
              (agree['reading'].isin(list(HOLDS_READINGS)))]
    cls = {(r.half, r.reading): r.agreement for r in x.itertuples()}
    want = [(h, r) for h in HALVES for r in HOLDS_READINGS]
    agree_all = all(cls.get(k) == 'agree' for k in want)
    not_agree = [f'{r} against half {h}: {cls.get((h, r))}' for h, r in want if cls.get((h, r)) != 'agree']
    r = rec[gate]
    found = [r['found'][h] for h in HALVES]
    picks = r['picks']
    tie = (f" The picks differ ({picks['a']} against half a, {picks['b']} against half b): near-ties (rule 5)."
           if r['picks_differ'] else f" The pick is {picks['a']} against both halves.")
    words = '; '.join(f"against half {h}: {r['found_wording'][h]}" +
                      (f" (worse at {', '.join(r['worse'][h])})" if r['worse'][h] else '') for h in HALVES)
    nr = no_rise.get(gate) or {}
    desc = ''
    if nr.get('at_every_soma_reading') is True:
        desc = (' Described: the three settings without a rise of the inhibition among KCs (F, B and G) are the three '
                'highest of the nine at every soma reading.')
    elif nr:
        miss = [rr for rr in nr['soma_readings'] if nr['readings'][rr]['no_rise_highest'] is not True]
        desc = (' Described: F, B and G are not the three highest of the nine at '
                f"{', '.join(miss)}.")
    agree_txt = ('the panels agree over the nine against both halves' if agree_all else
                 'the panels do not all agree over the nine (' + '; '.join(not_agree) + ')')
    if agree_all and all(f is True for f in found):
        return ['h'], f'(h) holds: {agree_txt}; megamat\'s pick {words}.' + tie + desc
    if any(f is None for f in found) and agree_all:
        return [], f'(h) undecided (a held-out panel not read): {agree_txt}; megamat\'s pick {words}.' + tie + desc
    return [], f'(h) does not hold: {agree_txt}; megamat\'s pick {words}.' + tie + desc


def ladder_low(cr: 'B.ClassRecord', src: 'E153m.Sources') -> Optional[dict]:
    """The low-concentration response of a setting from E102's saved ladder (E139's step0_e102_ladder.csv: the
    variant's e102_low_* columns), None if the ladder lacks it."""
    nm = B.PANEL_NAME_OF.get(cr.name, cr.name)
    exp, arm = E153m.setting_parts(nm)
    if exp not in ('E139', 'E136'):
        return None
    p = src.results / Path(*LADDER)
    x = src._csv(p)
    if x is None or 'variant' not in x.columns:
        return None
    hit = x[x['variant'].astype(str) == str(arm)]
    if not len(hit):
        return None
    r = hit.iloc[0]
    out = {k: (r[v] if v in r.index and pd.notna(r[v]) else None) for k, v in LADDER_LOW.items()}
    out['low_source'] = f"{src.rel(p)} ({arm}, E102's saved ladder)"
    return out


def step5_carries(classes_rows: pd.DataFrame, records: Sequence['B.ClassRecord'],
                  src: Optional['E153m.Sources'] = None, gates: Sequence[str] = OTHER_GATES) -> pd.DataFrame:
    """Every record that would hold under a gate other than the adopted one, what it carries as scored (E153's
    `step5` with disco's module); a low-concentration response missing in E153's sources from E102's saved ladder."""
    src = E153m.Sources() if src is None else src
    df = E153m.step5(classes_rows, records, src, gates=gates, mod=S)
    if not len(df):
        return df
    by = {cr.key: cr for cr in records}
    df = df.copy()
    for c in list(LADDER_LOW) + ['low_source']:          # a string or a number may go in (pandas 3 keeps dtypes)
        df[c] = df[c].astype(object)
    for i in df.index:
        if not str(df.at[i, 'low_source']).startswith(E153m.MISSING):
            continue
        lo = ladder_low(by[df.at[i, 'record']], src)
        if lo is not None:
            for k, v in lo.items():
                df.at[i, k] = v
    return df


# ---------------------------------------------------------------------------
# the lock, step 0 and the score

def check_lock(lock: Mapping, records: Optional[Sequence['B.ClassRecord']] = None) -> None:
    """The lock's gates, adopted gate, soma readings, margins and class are this module's; E150's agreement thresholds
    and sets are E150's lock's (ValueError otherwise)."""
    probs = []
    if list(lock.get('gates') or []) != list(GATES):
        probs.append(f"gates {lock.get('gates')} != {list(GATES)}")
    if lock.get('adopted') != ADOPTED:
        probs.append(f"adopted {lock.get('adopted')} != {ADOPTED}")
    if 'soma_readings' in lock and list(lock['soma_readings']) != [MEGAMAT_SOMA] + list(STEP2_HELDOUT):
        probs.append(f"soma_readings {lock['soma_readings']} != {[MEGAMAT_SOMA] + list(STEP2_HELDOUT)}")
    mg = (lock.get('definitions') or {}).get('margins', '')
    if mg and f'{N_SHUFFLES} shuffles' not in mg:
        probs.append(f"the lock's margins are not {N_SHUFFLES} shuffles")
    cl = (lock.get('classes') or {}).get('level_is_breadths', '')
    if cl and not ('0.8 or more' in cl and 'two thirds or more' in cl):
        probs.append("the lock's 'level is breadth's' is not 0.8 and two thirds")
    th = lock.get('thresholds') or {}
    if 'improve_se' in th and float(th['improve_se']) != float(B._e136().IMPROVE_SE):
        probs.append(f"improve_se {th['improve_se']} != E136's {B._e136().IMPROVE_SE}")
    if records is not None and lock.get('records') is not None:
        lk = [r['key'] for r in lock['records']]
        if lk != [cr.key for cr in records]:
            probs.append(f'the records differ from the lock ({len(lk)} in the lock, {len(records)} here)')
    if E150.LOCK_COPY.exists():
        pa = json.loads(E150.LOCK_COPY.read_text()).get('part_a') or {}
        t = pa.get('thresholds') or {}
        for k, v in (('agree_median', AGREE_MEDIAN), ('agree_share', AGREE_SHARE), ('n_boot', N_BOOT),
                     ('boot_seed', BOOT_SEED)):
            if k in t and float(t[k]) != float(v):
                probs.append(f"E150's {k} {t[k]} != {v}")
    if probs:
        raise ValueError('; '.join(probs))


def require_step0() -> dict:
    """disco's step 0 result (its `require_step0` where it has one, else results/.../step0.json); RuntimeError
    before it."""
    f = getattr(S, 'require_step0', None)
    if f is not None:
        return f()
    p = S.results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError("disco's step 0 first (experiments.E154_sharing_level_pattern --part step0)")
    return json.loads(p.read_text())


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = S.results_dir() / name
    tmp = path.with_name(f'.{path.name}.{S._host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _jsonable(x):
    return E153m._jsonable(x)


def mixing_summary(tables: pd.DataFrame) -> dict:
    ac = tables['autocorr1'].to_numpy(dtype=float)
    ok = np.isfinite(ac)
    return dict(n_tables=int(len(tables)), n_with_autocorr=int(ok.sum()),
                median_abs_autocorr1=float(np.median(np.abs(ac[ok]))) if ok.any() else None,
                max_abs_autocorr1=float(np.max(np.abs(ac[ok]))) if ok.any() else None,
                share_abs_autocorr1_above_0p2=float(np.mean(np.abs(ac[ok]) > 0.2)) if ok.any() else None,
                trades_per_table=sorted(set(int(x) for x in tables['n_trades'])),
                burn_in_per_odor=BURN_PER_ODOR, thin_per_odor=THIN_PER_ODOR, n_shuffles=N_SHUFFLES)


def score_steps_2_5(lock: Mapping, n_boot: int = N_BOOT, jobs: int = 1, log=print) -> dict:
    """Steps 2 and 5 on the saved runs and values (no simulation): the tables (OUTPUTS) to disco's `results_dir()`.
    Refuses before disco's step 0. Returns 'outcomes' (the letters of (e) and (h) that hold), 'readings' (a short
    reading per letter; also 'outcome_e' and 'outcome_h'), 'classes' and the tables' paths."""
    s0 = require_step0()
    t0 = time.time()
    commits = H.code_commits()
    records = S.class_records()
    check_lock(lock, records)
    # step 2
    tabs, pairs = step2_shuffles(jobs, log=log)
    levels, margins, flies, by_reading = step2_tables(tabs, pairs)
    le, te = outcome_e(by_reading)
    log(f'E154 step 2: {len(tabs)} tables, {time.time() - t0:.0f} s')
    # step 5
    no_class = list(s0.get('no_class_records') or [])
    values = {g: S.values_under(g) for g in GATES}
    cl = gate_classes(no_class)
    step3_check = None
    p3 = S.results_dir() / 'step3_classes.csv'
    if p3.exists():
        s3 = pd.read_csv(p3)
        if 'gate' in s3.columns and 'key' in s3.columns:
            s3 = s3[s3['gate'].isin(list(GATES))].set_index('key')['cls'].astype(str)
            mine = cl.set_index('key')['cls'].astype(str)
            j = mine.index.intersection(s3.index)
            step3_check = dict(rows=int(len(j)), same=int((mine.loc[j] == s3.loc[j]).sum()),
                               differ=mine.loc[j][mine.loc[j] != s3.loc[j]].index.tolist())
    picks, places, rec = step5_picks(values, cl)
    log(f'E154 step 5: picks and places, {time.time() - t0:.0f} s')
    agree = step5_agreement(E153m.read_by_halves(), n_boot, log=log)
    carries = step5_carries(cl, records)
    nr = no_rise_highest(values)
    lh, th_ = outcome_h(rec, agree, nr)
    paths = {}
    for k, df in (('levels', levels), ('margins', margins), ('flies', flies), ('picks', picks), ('places', places),
                  ('agreement', agree), ('carries', carries)):
        paths[k] = str(_write_csv(df, OUTPUTS[k]))
    holds = {g: cl[(cl['gate'] == g) & (cl['cls'] == 'holds')]['key'].tolist() for g in OTHER_GATES}
    picks_rec = {g: dict(rec[g], gate_name=S.GATE_NAMES[g]) for g in GATES}
    for g in OTHER_GATES:
        picks_rec[g]['holds_carried'] = holds[g]
    agree_summary = {f'{r.kind}|{r.gate}|{r.half}|{r.set}|{r.reading_a}|{r.reading}':
                     (r.wording if r.wording else f'read once: rho {r.rho:.3f}') for r in agree.itertuples()}
    classes = dict(level_is_breadths=by_reading, picks=picks_rec, panels_agree=agree_summary, no_rise_highest=nr)
    letters = le + lh
    res = dict(part='steps25', outcomes=letters, readings={'e': te, 'h': th_}, outcome_e=te, outcome_h=th_,
               classes=classes, mixing=mixing_summary(tabs), step3_check=step3_check, no_class_records=no_class,
               read_by_halves=list(E153m.read_by_halves()), n_boot=int(n_boot), choices=list(CHOICES),
               tables=paths, time=S._now(), host=S._host(), lock_sha256=lock.get('sha256'),
               seconds=round(time.time() - t0, 1))
    out = S.results_dir()
    G3._write_json(out / OUTPUTS['classes'], _jsonable(res))
    paths['classes'] = str(out / OUTPUTS['classes'])
    G3._write_json(out / OUTPUTS['provenance'], dict(part='steps25', script=SCRIPT, **commits, host=S._host(),
                                                     time=S._now(), lock_sha256=lock.get('sha256'),
                                                     step0_time=s0.get('time'), n_boot=int(n_boot), jobs=int(jobs),
                                                     shuffle_config=json.loads(_config())))
    paths['provenance'] = str(out / OUTPUTS['provenance'])
    return _jsonable(dict(outcomes=letters, readings={'e': te, 'h': th_}, outcome_e=te, outcome_h=th_,
                          classes=classes, tables=paths))


# ---------------------------------------------------------------------------
# the identities (printed, nothing written)

def _compare_tables(mine: pd.DataFrame, theirs: pd.DataFrame, on: Sequence[str], cols: Sequence[str]) -> dict:
    a = mine.set_index(list(on))
    b = theirs.set_index(list(on))
    j = a.index.intersection(b.index)
    out = dict(rows=int(len(j)), rows_theirs=int(len(b)), max_abs_diff={}, differ={})
    for c in cols:
        if c not in a.columns or c not in b.columns:
            continue
        x, y = a.loc[j, c], b.loc[j, c]
        xn, yn = pd.to_numeric(x, errors='coerce'), pd.to_numeric(y, errors='coerce')
        if xn.notna().any() or yn.notna().any():
            d = np.abs(xn.to_numpy(dtype=float) - yn.to_numpy(dtype=float))
            both_nan = xn.isna().to_numpy() & yn.isna().to_numpy()
            out['max_abs_diff'][c] = float(np.nanmax(np.where(both_nan, 0.0, d))) if len(d) else 0.0
        else:
            xs, ys = x.fillna('').astype(str), y.fillna('').astype(str)
            out['differ'][c] = [str(k) for k in j[(xs != ys).to_numpy()]]
    return out


def identities(log=print, mixing_tables: int = 3) -> dict:
    """On the real data, nothing written: (1) every saved setting's level on who responds re-read from its runs (on T,
    at every step 2 reading) and every fly's from its responders equal disco's `setting_levels` and `fly_levels`, and
    the signed level of disco's split; (2) the shuffle keeps both margins on every reading's first model table and
    first fly table, and on `mixing_tables` real tables the chain's expected level against independent chains; (3)
    the draws with the split kept equal E153's under its three gates (the first 20 draws) and disco's values at the
    identity weights under every gate; (4) under E153's gates (the adopted one first, E153's classes) the picks and
    places equal E153's step4_picks.csv and step4_places.csv."""
    from kcq import population_fit as PF
    out = {}
    t0 = time.time()
    # (1) the levels
    d_set, d_split, d_fly, d_fly_parts, n_set = {}, {}, {}, {}, {}
    first_model: Dict[str, np.ndarray] = {}
    first_fly: Dict[str, np.ndarray] = {}
    for r in STEP2_READINGS:
        fs = fly_tables(r)
        dl = S.fly_levels(r, WHO)
        t = P.table_of(r)
        F = t.fly_parts[WHO]
        od = reading_odors_of_parts(r)
        d_fly[r] = float(max(abs(level_of(X) - float(dl.loc[f])) for f, X in fs.items()))
        d_fly_parts[r] = float(max(np.nanmax(np.abs(pair_series(X, od).reindex(F.columns).to_numpy() -
                                                    F.loc[f].to_numpy(dtype=float))) for f, X in fs.items()))
        first_fly[r] = next(iter(fs.values()))
    lv = {r: saved_levels(r, WHO) for r in STEP2_READINGS}
    sp = {r: S.split_errors(r, list(P.reading_odors(r)), 'all') for r in STEP2_READINGS}
    fsides = {}
    for r in STEP2_READINGS:
        t = P.table_of(r)
        F = t.fly_parts[WHO].to_numpy(dtype=float)
        fsides[r] = (PF._nanmean_rows(F), PF._one_fly_unit(F))
    for nm in SETTINGS:
        tabs = setting_tables(nm)
        for (r, w), X in tabs.items():
            obs = pair_series(X, reading_odors_of_parts(r)).reindex(P.table_of(r).fly_parts[WHO].columns).to_numpy()
            d_set[r] = max(d_set.get(r, 0.0), abs(float(np.nanmean(obs)) - float(lv[r].loc[(nm, w)])))
            mu, unit = fsides[r]
            ok = np.isfinite(obs) & np.isfinite(mu)
            L = float(np.mean(obs[ok] - mu[ok])) / unit
            d_split[r] = max(d_split.get(r, 0.0), abs(L - float(sp[r].loc[(nm, w), f'{WHO}:level'])))
            n_set[r] = n_set.get(r, 0) + 1
            first_model.setdefault(r, X)
        log(f'identities: {nm} re-read, {time.time() - t0:.0f} s')
    out['levels'] = dict(settings_vs_setting_levels=d_set, settings_vs_split_level=d_split, flies_vs_fly_levels=d_fly,
                         flies_vs_saved_parts=d_fly_parts, n_tables=n_set, tol=IDENTITY_TOL,
                         passed=bool(max(list(d_set.values()) + list(d_split.values()) + list(d_fly.values()) +
                                         list(d_fly_parts.values())) <= IDENTITY_TOL))
    # (2) the shuffle on real tables
    mk = {}
    for r in STEP2_READINGS:
        for lab, X in (('model', first_model.get(r)), ('fly', first_fly.get(r))):
            if X is None:
                continue
            sh = margin_shuffle(X, n=20, seed=table_seed('identity', r, lab), keep=True)
            D = np.isfinite(X)
            Y0 = np.where(D, X, 0) > 0.5
            mk[f'{r}|{lab}'] = bool(all(np.array_equal(Y.sum(0), Y0.sum(0)) and np.array_equal(Y.sum(1), Y0.sum(1))
                                        and not (Y & ~D).any() for Y in sh.tables))
    out['margins_kept'] = dict(tables=mk, passed=bool(all(mk.values())))
    mix = {}
    for r in list(STEP2_READINGS)[:mixing_tables]:
        X = first_model[r]
        sh = margin_shuffle(X, seed=table_seed('mixing', r))
        ind = np.array([margin_shuffle(X, n=1, seed=table_seed('mixing', r, i), burn_in=4 * BURN_PER_ODOR *
                                       X.shape[1]).levels[0] for i in range(50)])
        se = float(np.sqrt(np.var(sh.levels) / len(sh.levels) + np.var(ind) / len(ind)))
        mix[r] = dict(chain=sh.level, independent=float(ind.mean()), diff=float(sh.level - ind.mean()), se=se,
                      z=float((sh.level - ind.mean()) / se) if se > 0 else None, autocorr1=sh.autocorr1,
                      observed=level_of(X))
    out['mixing'] = mix
    log(f'identities: shuffles, {time.time() - t0:.0f} s')
    # (3) the draws
    names = list(dict.fromkeys(list(SETS['all']) + [FAMILY]))
    d_e153, d_disco = [], []
    for h in HALVES:
        mine = megamat_draws(h, names, gates=list(GATES), n_boot=20)
        for g in G3.GATES:
            theirs = E153m.megamat_draw_values(g, h, names, n_boot=20)
            d_e153.append(float(np.nanmax(np.abs(mine[g] - theirs))))
        one = megamat_draws(h, names, gates=list(GATES), identity=True)
        for g in GATES:
            b = S.megamat_stage_error(g, h, names).reindex(names).to_numpy(dtype=float)
            ok = np.isfinite(one[g][0]) | np.isfinite(b)
            d_disco.append(float(np.nanmax(np.abs(one[g][0][ok] - b[ok]))))
    for r in HELDOUT_READINGS:
        mine = heldout_draws(r, names, 'resamples', gates=list(GATES), n_boot=20)
        for g in G3.GATES:
            theirs = E153m.heldout_draw_values(g, r, names, 'resamples', n_boot=20)
            d_e153.append(float(np.nanmax(np.abs(mine[g] - theirs))))
        one = heldout_draws(r, names, 'resamples', gates=list(GATES), identity=True)
        for g in GATES:
            b = G3._setting_values_of(S.gate_errors(r, P.reading_odors(r), 'all', g), names).to_numpy(dtype=float)
            d_disco.append(float(np.nanmax(np.abs(one[g][0] - b))))
    out['draws'] = dict(vs_e153_max_abs_diff=float(max(d_e153)), vs_disco_identity_max_abs_diff=float(max(d_disco)),
                        tol=IDENTITY_TOL, passed=bool(max(d_e153) <= IDENTITY_TOL and max(d_disco) <= IDENTITY_TOL))
    log(f'identities: draws, {time.time() - t0:.0f} s')
    # (4) the picks and places against E153's
    records = S.class_records()
    values = {g: S.values_under(g) for g in GATES}
    s0 = {}
    try:
        s0 = G3.require_step0()
    except Exception:          # a check beside; E153's step 0 names its no-class records
        pass
    cl = E153m.gate_classes(values, records, list(s0.get('no_class_records') or []))
    picks, places, _ = step5_picks(values, cl, gates=list(G3.GATES))
    e153 = G3.results_dir()
    pk = pd.read_csv(e153 / 'step4_picks.csv')
    pl = pd.read_csv(e153 / 'step4_places.csv')
    out['picks_vs_e153'] = _compare_tables(picks, pk, ['gate', 'half'], ['pick', 'pick_value', 'family_value',
                                                                         'runner_up', 'runner_up_value', 'margin',
                                                                         'pick_cls', 'found_again', 'found_class',
                                                                         'worse_panels', 'key'])
    out['places_vs_e153'] = _compare_tables(places, pl, ['gate', 'half', 'reading'],
                                            ['place', 'pick_value', 'lowest_setting', 'lowest_value', 'family_value',
                                             'change', 'se', 'spread', 'regret', 'key'])
    num = list(out['picks_vs_e153']['max_abs_diff'].values()) + list(out['places_vs_e153']['max_abs_diff'].values())
    out['picks_places_passed'] = bool(max(num) <= 1e-9 and not any(out['picks_vs_e153']['differ'].values()) and
                                      not any(out['places_vs_e153']['differ'].values()))
    out['seconds'] = round(time.time() - t0, 1)
    log(json.dumps(_jsonable(out), indent=1, default=str))
    return out


PARTS: Tuple[str, ...] = ('steps25', 'identities')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--n-boot', type=int, default=N_BOOT, help='resamples per panel (default E150 N_BOOT)')
    ap.add_argument('--jobs', type=int, default=1, help="processes for step 2's shuffles (one setting each)")
    a = ap.parse_args(argv)
    if a.part == 'identities':
        identities()
        return
    lock = S.require_lock()
    require_step0()
    print(json.dumps(score_steps_2_5(lock, a.n_boot, a.jobs), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

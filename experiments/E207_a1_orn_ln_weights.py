#!/usr/bin/env python3
"""E207's amendment a1 (step 1b): which glomeruli drive the LN pool, at the PN stage alone (Tom's question of 2026-12-31
about 14:50; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 14:54; the specification is the
shared directory's notes/dec31_E207_a1_orn_ln_spec.txt, by its sha256 in the lock; code by hal's Opus code subagent).

Glomerulus g's weight w_g in the LN pool's drive: the weighted mean of the ORN rates (E208's `weighted_mean`), fed to
E135's `ln_layer_mean` and E207's `pn_layer_sens` with s = 1 and q = 0 (`run_pool`). The model has w_g = 1. Megamat's
recorded PN dendrites only; no model is run and olfsysm is not changed.

The rungs, on E207's 28 glomeruli, at its two normalizations, the gains G's in every one:
- G: E207's, as saved;
- G1: G with olfsysm's ln_inhsc times one fitted factor, 1/20 to 20 (E208's `lnsc`);
- Wa: G1 with w = E208's `power_weights` of the counted ORN->LN synapses to a power a, 0 to 2;
- Wb: G1 with w_g = exp(u_g) for the glomeruli with megamat input, |u_g| <= ln 4, fitted to loss / (G1's loss) + lam x
  mean(u_g^2), lam chosen inside each fit (`Fits.choose_lam`);
- C: the yardstick, never a model: G1 with the evoked part of the pool's mean times c_o per odor, 0.25 to 4, fitted on a
  half's flies over all 17 odors and read on the other half's over the same odors.

The table behind the fits (`tabulate`). The ORN layer is linear, so odor o's pool mean is its level before the odor times
1 + r_o f(t), with one time course f for all; and the factor on ln_inhsc is a scale of the pool's mean (its cube root),
exactly. So every rung's PN rates depend on two numbers: p, the log of that scale times the level before the odor (the
same for every odor), and v_o = log(1 + r_o). They are tabulated on a grid of both and interpolated by cubic splines with
their slopes; each fit ends with the exact run.

The lock is its own file, experiments/E207_a1_lock.json (its 'departure' says why it is not a block in E207's), copied to
results/E207_antennal_lobe_sensitivity/a1/lock.json; every part that writes a record refuses to run where it, E207's lock,
the specification or E207's records are not the ones it names. In a1/: lock.json, identity.json, pieces/<piece>.json,
score.json, rungs.csv, fits.csv, weights.csv, resting.csv, diagnostics.csv, provenance.json. The tables are kept in
outputs/E207_antennal_lobe_sensitivity/a1_tables/, by content, for every lane of a host.

Usage (from the repository root, with -m; the lock committed and this checkout's read path clean):
    export OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2 OPENBLAS_NUM_THREADS=2        # numpy, about one core a lane
    PY="nice -n 10 ./venv/bin/python -u -m experiments.E207_a1_orn_ln_weights"
    $PY --part identity --dry              # the stop rule, written to outputs/ only; needs no lock
    $PY --part copy-lock
    $PY --part identity                    # the stop rule, of record; no fit
    $PY --part fit --lane hal-1            # any number of lanes; each takes the pieces no other has claimed
    $PY --part list
    $PY --part score
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
import inspect
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import optimize

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_antennal_lobe_sensitivity as E207
from experiments import E208_antennal_lobe_terms as L8
from kcq import harness as H

LABEL = 'E207 a1'
SCRIPT = 'experiments/E207_a1_orn_ln_weights.py'
LOCK_COPY = H.HERE / 'experiments' / 'E207_a1_lock.json'
LOCK_NAME = 'lock.json'
SPEC_FILE = 'notes/dec31_E207_a1_orn_ln_spec.txt'
SPEC_SHA256 = 'bc82ed717bb972ad48fb92b16d3dfb53421aa91b8a7bd5a2654aa5981df54f38'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 14:54'

# ---------------------------------------------------------------------------
# the constants the lock holds (`check_lock`); E207's own (norms, readings, folds, permutations, rule) are E207's

RUNGS: Tuple[str, ...] = ('G1', 'Wa', 'Wb', 'C')
MODELS: Tuple[str, ...] = ('G1', 'Wa', 'Wb')                  # the rungs that can be kept
BASELINE: Dict[str, str] = {'G1': 'G', 'Wa': 'G1', 'Wb': 'G1', 'C': 'G1'}
DEALT: Tuple[str, ...] = ('Wa', 'Wb')
PROFILE = 'orn_ln'
FACTOR_BOUNDS: Tuple[float, float] = (1.0 / 20.0, 20.0)
A_BOUNDS: Tuple[float, float] = (0.0, 2.0)
W_BOUNDS: Tuple[float, float] = (0.25, 4.0)
C_BOUNDS: Tuple[float, float] = (0.25, 4.0)
LAMS: Tuple[float, ...] = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
TIE = 1e-9                      # left-out losses this close (one-fly units) are a tie: it goes to the larger lam
DEAL_TAG = 2075
N_DEALS_RHO = 10000
N_P, N_V = 25, 25               # the table's knots in p and v
N_SCAN = 81                     # the scan's values in one dimension (E207's n_grid); in two, 41 x 21
TABLE_START_S = -0.45           # the table's PNs start here, 20 of their time constants before a window opens
MIN_RISE = 0.05                 # the table's lowest pool mean with the odor on, over that before it

PARTS_READ: Tuple[str, ...] = ('matrix/values',)

CODE_FILES: Tuple[str, ...] = tuple(dict.fromkeys((
    SCRIPT, 'experiments/E207_a1_lock.json', *E207.CODE_FILES, 'experiments/E208_antennal_lobe_terms.py')))


def a1_dir() -> Path:
    """<shared>/results/E207_antennal_lobe_sensitivity/a1/ (created)."""
    d = E207.out_dir() / 'a1'
    d.mkdir(parents=True, exist_ok=True)
    return d


def pieces_dir() -> Path:
    d = a1_dir() / 'pieces'
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------------------
# the exact run

def input_names(stage) -> List[str]:
    """The glomeruli with input on the stage's panel (E208's `input_glomeruli`)."""
    return [g for g, h in zip(stage.glomeruli, L8.input_glomeruli(stage)) if h]


def weight_vector(stage, weights: Optional[Mapping[str, float]]) -> np.ndarray:
    """Weights by glomerulus over the stage's glomeruli, 1 where not given; KeyError for one that is not the stage's."""
    d = dict(weights or {})
    if set(d) - set(stage.glomeruli):
        raise KeyError(f'not glomeruli of the stage: {sorted(set(d) - set(stage.glomeruli))}')
    return np.array([float(d.get(g, 1.0)) for g in stage.glomeruli])


def pool_traces(stage, sp, weights: Optional[Mapping[str, float]] = None, c: Optional[Mapping[str, float]] = None
                ) -> Tuple[np.ndarray, np.ndarray]:
    """The LN layer's two traces (odors x steps) of the weighted pool: E208's `weighted_mean`, its part above the level
    before the odor times c by odor (1 where not given), through E135's `ln_layer_mean`."""
    orn = stage.orn()
    m = L8.weighted_mean(orn, weight_vector(stage, weights))
    if c:
        if set(c) - set(stage.odors):
            raise KeyError(f'not odors of the stage: {sorted(set(c) - set(stage.odors))}')
        pre = m[:, :1]
        m = pre + np.array([float(c.get(o, 1.0)) for o in stage.odors])[:, None] * (m - pre)
    return AL.ln_layer_mean(sp, m, orn.shape[1])


def run_pool(stage, norm: str, gains: Mapping[str, float], factor: float = 1.0,
             weights: Optional[Mapping[str, float]] = None, c: Optional[Mapping[str, float]] = None,
             reading: str = 'stage', full: bool = False):
    """The PNs' evoked rates (the stage's glomeruli x odors, Hz), run exactly.

    Args:
        norm: E207's normalization ('family' or 'fitted').
        gains: G's gains on the PNs' own drives (1 where not given).
        factor: on olfsysm's ln_inhsc.
        weights: the glomeruli's weights in the pool's mean (1 where not given).
        c: the odors' factors on the evoked part of the pool's mean (1 where not given).
        reading: E135's `windows`.
        full: the rates over time instead (odors x glomeruli x steps).
    """
    sp = stage.sp.with_global(dict(E207.NORMS[norm], ln_inhsc=stage.sp.ln_inhsc * float(factor)))
    inhA, inhB = pool_traces(stage, sp, weights, c)
    n = len(stage.glomeruli)
    x = E207.pn_layer_sens(sp, stage.spont, stage.orn(), inhA, inhB, np.arange(n), weight_vector(stage, gains),
                           np.ones(n), np.zeros(n), reading, full)
    return x if full else pd.DataFrame(x, index=stage.glomeruli, columns=stage.odors)


def run_terms(stage, norm: str, r: Mapping, reading: str = 'stage') -> pd.DataFrame:
    """`run_pool` of a fit's record (`Fits.fit`): its gains, factor, weights and c."""
    return run_pool(stage, norm, r['gains'], r['factor'], r.get('weights'), r.get('c'), reading)


def resting_rates(stage, norm: str, r: Mapping) -> pd.Series:
    """Each PN's mean rate (Hz) over E207's baseline window before the odor (its `resting_rates`)."""
    x = run_pool(stage, norm, r['gains'], r['factor'], r.get('weights'), r.get('c'), full=True)
    pre = AL.windows(stage.sp, 'stage')[1].astype(bool)
    return pd.Series(x[:, :, pre].mean(axis=(0, 2)), index=stage.glomeruli)


# ---------------------------------------------------------------------------
# the table: the rates over (p, v), and their interpolation

def _extreme_ratio(a: np.ndarray, b: np.ndarray, free: np.ndarray, sign: int) -> float:
    """The largest (sign 1) or smallest (-1) of sum(w a) / sum(w b) over W_BOUNDS' weights of the `free` entries, the
    others at 1, b above 0 (Dinkelbach's iteration)."""
    q = a.sum() / b.sum()
    for _ in range(100):
        w = np.where(free, np.where(sign * (a - q * b) > 0, W_BOUNDS[1], W_BOUNDS[0]), 1.0)
        n = (w * a).sum() / (w * b).sum()
        if abs(n - q) < 1e-12:
            break
        q = n
    return float(q)


@dataclass
class Pool:
    """What the pool's mean is made of: each glomerulus's rate before the odor and its rise by odor (the stage's), which
    glomeruli have input, the counted profile over its mean by glomerulus (NaN for one without a count)."""
    spont: np.ndarray
    delta: np.ndarray
    has: np.ndarray
    counted: np.ndarray

    @classmethod
    def of(cls, stage, profile: Mapping[str, float]) -> 'Pool':
        v = np.array([float(profile.get(g, np.nan)) for g in stage.glomeruli])
        return cls(stage.spont, stage.delta.to_numpy(dtype=float), L8.input_glomeruli(stage), v / np.nanmean(v))

    def coordinates(self, phi: float, w: np.ndarray) -> Tuple[float, np.ndarray]:
        """(p, v by odor) at the log factor phi and the weights w."""
        pre, on = (w * self.spont).sum(), w @ (self.spont[:, None] + self.delta)
        return float(phi / 3.0 + np.log(pre / self.spont.sum())), np.log(np.maximum(on / pre, MIN_RISE))

    def slopes(self, w: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """(dp / d log w by glomerulus, dv / d log w, glomeruli x odors)."""
        a = w[:, None] * (self.spont[:, None] + self.delta)
        pre = w * self.spont / (w * self.spont).sum()
        return pre, a / a.sum(axis=0) - pre[:, None]

    def power(self, a: float) -> Tuple[np.ndarray, np.ndarray]:
        """(the counted profile's weights at the power a, E208's `power_weights`; their logs' slope along a)."""
        ok = np.isfinite(self.counted)
        w, d = np.ones(len(ok)), np.zeros(len(ok))
        q = self.counted[ok] ** float(a)
        w[ok] = q / q.mean()
        lg = np.log(self.counted[ok])
        d[ok] = lg - (q * lg).sum() / q.sum()
        return w, d

    def ranges(self) -> Tuple[Tuple[float, float], Tuple[float, float]]:
        """The ranges of p and v over every rung's bounds."""
        on, total = self.spont[:, None] + self.delta, self.spont.sum()
        co = [self.coordinates(0.0, self.power(a)[0]) for a in np.linspace(*A_BOUNDS, 41)]
        p = [x[0] for x in co]
        p += [float(np.log((np.where(self.has, b, 1.0) * self.spont).sum() / total)) for b in W_BOUNDS]
        v = [f(x[1]) for x in co for f in (np.min, np.max)]
        v += [np.log(max(_extreme_ratio(on[:, o], self.spont, self.has, s), MIN_RISE)) for o in range(on.shape[1])
              for s in (-1, 1)]
        r = on.sum(axis=0) / total - 1.0
        v += [np.log(max(1.0 + c * x, MIN_RISE)) for c in C_BOUNDS for x in (r.min(), r.max())]
        lf = np.log(FACTOR_BOUNDS[1]) / 3.0
        return (float(min(p) - lf), float(max(p) + lf)), (float(min(v)), float(max(v)))


def _spline_matrix(n: int) -> np.ndarray:
    """The coefficients (n + 2) of the uniform cubic B-spline through n values, not-a-knot at both ends, as a matrix."""
    A = np.zeros((n + 2, n + 2))
    for k in range(n):
        A[k + 1, k:k + 3] = np.array([1.0, 4.0, 1.0]) / 6.0
    A[0, :5] = A[-1, -5:] = [1.0, -4.0, 6.0, -4.0, 1.0]
    return np.linalg.inv(A)[:, 1:-1]


def _basis(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The four B-splines at the fraction x of a knot interval, and their slopes (last axis)."""
    y = 1.0 - x
    b = np.stack([y ** 3, 3 * x ** 3 - 6 * x ** 2 + 4, 3 * y ** 3 - 6 * y ** 2 + 4, x ** 3], axis=-1) / 6.0
    d = np.stack([-y ** 2, 3 * x ** 2 - 4 * x, -(3 * y ** 2 - 4 * y), x ** 2], axis=-1) / 2.0
    return b, d


@dataclass
class PoolTable:
    """The shared PNs' rates over the grid of p and v (`tabulate`), as cubic B-spline coefficients: knots of p x glomeruli
    x odors x knots of v."""
    coef: np.ndarray
    p_range: Tuple[float, float]
    v_range: Tuple[float, float]

    @classmethod
    def from_values(cls, Y: np.ndarray, p_range, v_range) -> 'PoolTable':
        """From the rates at the knots (p x v x glomeruli x odors)."""
        a = np.einsum('ip,pvgo->ivgo', _spline_matrix(Y.shape[0]), Y)
        return cls(np.ascontiguousarray(np.einsum('jv,ivgo->igoj', _spline_matrix(Y.shape[1]), a)), tuple(p_range),
                   tuple(v_range))

    def _at(self, x, rng, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        h = (rng[1] - rng[0]) / (n - 1)
        pos = (np.asarray(x, dtype=float) - rng[0]) / h
        inside = (pos >= 0) & (pos <= n - 1)
        pos = np.clip(pos, 0.0, n - 1.0)
        i = np.minimum(pos.astype(int), n - 2)
        b, d = _basis(pos - i)
        return i, b, d / h * np.asarray(inside, dtype=float)[..., None], inside

    def rates(self, p: float, v: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(rates, slope along p, slope along v), glomeruli x odors, at one p and each odor's v; a coordinate outside the
        grid is held at its end, with slope 0."""
        i, b, d, _ = self._at(p, self.p_range, self.coef.shape[0] - 2)
        j, bv, dv, _ = self._at(v, self.v_range, self.coef.shape[3] - 2)
        block = self.coef[i:i + 4]
        o = np.arange(self.coef.shape[2])[:, None]
        k = j[:, None] + np.arange(4)
        X, Xp = (np.tensordot(w, block, axes=(0, 0))[:, o, k] for w in (b, d))
        return (X * bv).sum(-1), (Xp * bv).sum(-1), (X * dv).sum(-1)

    def of(self, columns: Sequence[int]) -> 'PoolTable':
        """The table of some of its odors."""
        return PoolTable(self.coef[:, :, list(columns)], self.p_range, self.v_range)


def time_course(sp) -> np.ndarray:
    """f(t): the ORN rate over time for a rise of 1 from 0; every ORN's rate is its rate before the odor + its rise x f."""
    return AL.orn_layer(sp, np.zeros(1), np.ones((1, 1)))[0, 0]


def tabulate(stage, norm: str, gains: Mapping[str, float], glomeruli: Sequence[str], pool: Pool,
             n: Optional[Tuple[int, int]] = None) -> PoolTable:
    """The rates of `glomeruli` on every odor of the stage over the grid of (p, v) of the pool's `ranges`: E135's LN layer
    at the grid's pool means, then E207's PN layer at s = 1 and q = 0, in single precision and from TABLE_START_S on; `n`
    knots (default N_P, N_V)."""
    n = (N_P, N_V) if n is None else n
    sp = stage.sp.with_global(E207.NORMS[norm])
    pr, vr = pool.ranges()
    f = time_course(sp)
    P, V = (x.ravel() for x in np.meshgrid(np.linspace(*pr, n[0]), np.linspace(*vr, n[1]), indexing='ij'))
    m = pool.spont.mean() * np.exp(P)[:, None] * (1.0 + np.expm1(V)[:, None] * f[None, :])
    win, pre = AL.windows(sp, 'stage')
    a, z = int(np.searchsorted(AL.step_times(sp), TABLE_START_S)), int(np.flatnonzero(win)[-1]) + 1
    inhA, inhB = AL.ln_layer_mean(sp, m, len(stage.glomeruli))
    div = (sp.pn_inhsc / (sp.pn_inhadd + E207.lateral_signal(inhA[:, a:z], inhB[:, a:z]))).astype(np.float32)
    gi = [stage.glomeruli.index(g) for g in glomeruli]
    g = np.array([float(gains.get(x, 1.0)) for x in glomeruli])
    amp = (g[:, None] * stage.delta.to_numpy(dtype=float)[gi]).ravel()
    s = np.repeat(stage.spont[gi], len(stage.odors))
    target0 = (s * sp.pn_inhsc / (stage.spont.sum() + sp.pn_inhadd)).astype(np.float32)[None, :]
    k, r = np.float32(sp.pn_tanhsc / 200.0), np.float32(sp.dt / sp.pn_taum)
    pn = np.broadcast_to(s.astype(np.float32), (len(P), len(s))).copy()
    acc = np.zeros((2, *pn.shape))
    for t in range(a + 1, z):
        x = ((amp * f[t - 1] + sp.pn_offset).astype(np.float32) * k)[None, :] * div[:, t - 1 - a:t - a]
        np.tanh(x, out=x)
        x *= np.float32(200.0)
        x += target0
        x -= pn
        x *= r
        pn += x
        np.maximum(pn, np.float32(0.0), out=pn)
        if win[t]:
            acc[0] += pn
        if pre[t]:
            acc[1] += pn
    Y = acc[0] / win.sum() - acc[1] / pre.sum()
    return PoolTable.from_values(Y.reshape(*n, len(gi), len(stage.odors)), pr, vr)


# ---------------------------------------------------------------------------
# the fits

def loss_and_slope(U: np.ndarray, target) -> Tuple[float, np.ndarray]:
    """E135's `matrix_loss_array` of finite rates (glomeruli x the target's odors) and its slope along each of them."""
    mf, vf, m, unit = target.loss_terms()
    mean, sd = float(U.mean()), float(U.std())
    if not sd > 0:
        return AL.matrix_loss_array(U, target), np.zeros_like(U)
    Z = (U - mean) / sd
    d = np.sqrt(vf) * Z + mf - m.reshape(U.shape)
    ok = np.isfinite(d)
    d = np.where(ok, d, 0.0)
    rms = float(np.sqrt((d ** 2).sum() / ok.sum()))
    q = d * np.sqrt(vf)
    g = (q - q.mean() - Z * (q * Z).mean()) / sd
    return rms / unit, g / (ok.sum() * rms * unit) if rms > 0 else np.zeros_like(U)


def left_out_loss(U: np.ndarray, fit_target, target, fold: Sequence[str]) -> float:
    """The loss on the odors `fold` of `target` that `fit_target` (the same flies without them) did not see: the root mean
    square of the flies' mean dendrites there less the prediction, through the affine curve of the fit's own odors (E135's
    `fold_map`), in `target`'s one-fly units. `U`: the rates on the fit's odors and then the fold's."""
    mf, vf, _, _ = fit_target.loss_terms()
    _, _, m, unit = target.loss_terms()
    x = U[:, :len(fit_target.odors)]
    m = m.reshape(len(target.glomeruli), -1)[:, [target.odors.index(o) for o in fold]]
    d = np.sqrt(vf) * (U[:, len(fit_target.odors):] - x.mean()) / x.std() + mf - m
    return float(np.sqrt(np.nanmean(d ** 2)) / unit)


def _bounded(f, z0: np.ndarray, bounds: Sequence[Tuple[float, float]]) -> optimize.OptimizeResult:
    """E207's fit routine, L-BFGS-B, with the slopes given."""
    return optimize.minimize(f, z0, jac=True, method='L-BFGS-B', bounds=bounds, options=dict(maxiter=E207.FIT_MAXITER))


def _scan(f, lo: float, hi: float, n: int = N_SCAN) -> float:
    """The minimum of f on [lo, hi]: a scan and a bounded search around its best (E207's `fit_scale`)."""
    xs = np.linspace(lo, hi, n)
    ys = np.array([f(x) for x in xs])
    k = int(np.argmin(ys))
    r = optimize.minimize_scalar(f, bounds=(xs[max(k - 1, 0)], xs[min(k + 1, n - 1)]), method='bounded',
                                 options=dict(xatol=1e-6))
    return float(r.x) if float(r.fun) < ys[k] else float(xs[k])


def bound_of(value: float, lo: float, hi: float) -> str:
    """'low' or 'high' for a value within E207's AT_BOUND of an end of its range, else ''."""
    x = (value - lo) / (hi - lo)
    return 'low' if x <= E207.AT_BOUND else 'high' if x >= 1.0 - E207.AT_BOUND else ''


class Fits:
    """The rungs' fits on E135's `Step1` context (E207's `step1_context`), each reading only its target's flies and odors.

    Args:
        ctx: E135's `Step1`.
        profile: the counted ORN->LN synapses by glomerulus.
        tables: a folder for the tables, shared by lanes (None: kept in memory only).
    """

    def __init__(self, ctx, profile: Mapping[str, float], tables: Optional[Path] = None):
        self.ctx, self.stage, self.gl = ctx, ctx.stage, list(ctx.gl)
        self.profile = {str(g): float(v) for g, v in profile.items()}
        self.context = L8.LobeContext({PROFILE: self.profile})
        self.pool = Pool.of(self.stage, self.profile)
        self.free = input_names(self.stage)
        self.dir = tables
        self._base = E207.Cells(ctx)
        self._stage_sha = E207.stage_record(self.stage)['sha256']
        self._real: Dict[tuple, object] = {}
        self._tables: Dict[tuple, PoolTable] = {}
        self._phi: Dict[tuple, float] = {}

    # what the real labels give, whatever the target's

    def real(self, t):
        """The target of t's flies and odors with the recorded labels."""
        k = AL._key(t)
        if k not in self._real:
            c = self.ctx
            self._real[k] = AL.Target.make(AL.flies_subset(c.pop, t.flies.flies), t.odors, self.gl, PARTS_READ)
        return self._real[k]

    def gains(self, norm: str, t) -> Dict[str, float]:
        """G's gains of t's flies and odors (E207's `Cells.gains`)."""
        return self._base.gains(norm, self.real(t))

    def table(self, norm: str, t) -> PoolTable:
        """The table at G's gains of t's flies and odors."""
        k = (norm, *AL._key(t))
        if k not in self._tables:
            g = self.gains(norm, t)
            if len(self._tables) >= 32:
                self._tables.clear()
            self._tables[k] = self._stored(norm, g)
        return self._tables[k]

    def _stored(self, norm: str, gains: Mapping[str, float]) -> PoolTable:
        def make():
            return tabulate(self.stage, norm, gains, self.gl, self.pool)
        if self.dir is None:
            return make()
        code = ''.join(inspect.getsource(x) for x in (tabulate, PoolTable, Pool, _spline_matrix))
        key = E207._sha_text(json.dumps(E207._js(dict(stage=self._stage_sha, norm=E207.NORMS[norm], gains=gains, gl=self.gl,
                                                      profile=self.profile, n=[N_P, N_V], start=TABLE_START_S,
                                                      bounds=[FACTOR_BOUNDS, A_BOUNDS, W_BOUNDS, C_BOUNDS, MIN_RISE],
                                                      code=code)), sort_keys=True))
        p = Path(self.dir) / f'{key[:32]}.npy'
        pr, vr = self.pool.ranges()
        if p.exists():
            return PoolTable(np.load(p), pr, vr)
        tab = make()
        tmp = p.with_name(f'.{p.stem}.{os.getpid()}.npy')
        np.save(tmp, tab.coef)
        os.replace(tmp, p)
        return tab

    def log_factor(self, norm: str, t) -> float:
        """G1's fitted log factor on t's flies and odors with the recorded labels."""
        k = (norm, *AL._key(t))
        if k not in self._phi:
            self._phi[k] = self._level(norm, self.real(t))
        return self._phi[k]

    # the fits on the table

    def _columns(self, odors: Sequence[str]) -> List[int]:
        return [self.stage.odors.index(o) for o in odors]

    def _level(self, norm: str, t) -> float:
        tab, ones = self.table(norm, t).of(self._columns(t.odors)), np.ones(len(self.stage.glomeruli))
        cols = self._columns(t.odors)

        def f(phi):
            p, v = self.pool.coordinates(phi, ones)
            return loss_and_slope(tab.rates(p, v[cols])[0], t)[0]
        return _scan(f, *np.log(FACTOR_BOUNDS))

    def _power(self, norm: str, t, phi0: float, hold: bool) -> Tuple[float, float, int]:
        """Wa: (log factor, a, iterations): a scan, then E207's routine from its best and from G1; with `hold` a alone."""
        cols = self._columns(t.odors)
        tab = self.table(norm, t).of(cols)

        def f(z):
            w, dw = self.pool.power(z[1])
            p, v = self.pool.coordinates(z[0], w)
            U, Up, Uv = tab.rates(p, v[cols])
            L, g = loss_and_slope(U, t)
            sp, sv = self.pool.slopes(w)
            dp = (g * Up).sum()
            return L, np.array([dp / 3.0, dp * (sp @ dw) + (g * Uv).sum(axis=0) @ (dw @ sv[:, cols])])
        if hold:
            return phi0, _scan(lambda a: f((phi0, a))[0], *A_BOUNDS), 0
        lf = tuple(np.log(FACTOR_BOUNDS))
        grid = [(x, a) for x in np.linspace(*lf, 41) for a in np.linspace(*A_BOUNDS, 21)]
        best = grid[int(np.argmin([f(z)[0] for z in grid]))]
        rs = [_bounded(f, np.array(z), [lf, A_BOUNDS]) for z in (best, (phi0, 0.0))]
        r = min(rs, key=lambda x: float(x.fun))
        return float(r.x[0]), float(r.x[1]), int(r.nit)

    def _free(self, norm: str, t, phi0: float, lam: float, hold: bool) -> Tuple[float, np.ndarray, int]:
        """Wb at one lam: (log factor, u of the glomeruli with input, iterations), from G1; with `hold` u alone."""
        cols, has = self._columns(t.odors), self.pool.has
        tab, n = self.table(norm, t).of(cols), int(has.sum())
        lu = tuple(np.log(W_BOUNDS))

        def loss(phi, u):
            w = np.ones(len(has))
            w[has] = np.exp(u)
            p, v = self.pool.coordinates(phi, w)
            U, Up, Uv = tab.rates(p, v[cols])
            L, g = loss_and_slope(U, t)
            sp, sv = self.pool.slopes(w)
            dp = (g * Up).sum()
            return L, dp / 3.0, dp * sp[has] + sv[has][:, cols] @ (g * Uv).sum(axis=0)
        L0 = loss(phi0, np.zeros(n))[0]

        def f(z):
            u = z if hold else z[1:]
            L, dphi, du = loss(phi0 if hold else z[0], u)
            du = du / L0 + 2.0 * lam * u / n
            return L / L0 + lam * float(np.mean(u ** 2)), du if hold else np.concatenate([[dphi / L0], du])
        r = _bounded(f, np.zeros(n) if hold else np.concatenate([[phi0], np.zeros(n)]),
                     [lu] * n if hold else [tuple(np.log(FACTOR_BOUNDS))] + [lu] * n)
        return (phi0, r.x, int(r.nit)) if hold else (float(r.x[0]), r.x[1:], int(r.nit))

    def _by_odor(self, norm: str, t, phi0: float) -> Tuple[np.ndarray, int]:
        """C: (log c of t's odors, iterations), from 1, at G1's factor."""
        cols = self._columns(t.odors)
        tab = self.table(norm, t).of(cols)
        p, v = self.pool.coordinates(phi0, np.ones(len(self.pool.has)))
        r1 = np.expm1(v[cols])

        def f(z):
            x = 1.0 + np.exp(z) * r1
            U, _, Uv = tab.rates(p, np.log(np.maximum(x, MIN_RISE)))
            L, g = loss_and_slope(U, t)
            return L, (g * Uv).sum(axis=0) * np.where(x > MIN_RISE, (x - 1.0) / x, 0.0)
        r = _bounded(f, np.zeros(len(cols)), [tuple(np.log(C_BOUNDS))] * len(cols))
        return r.x, int(r.nit)

    def _rates(self, tab: PoolTable, phi: float, w: np.ndarray, odors: Sequence[str]) -> np.ndarray:
        p, v = self.pool.coordinates(phi, w)
        cols = self._columns(odors)
        return tab.of(cols).rates(p, v[cols])[0]

    def choose_lam(self, norm: str, t, control: bool = False) -> Tuple[Optional[float], List[dict]]:
        """Wb's lam for a fit to t, by leaving out t's own folds one at a time: each value's mean left-out loss
        (`left_out_loss`) over the folds; the lowest wins and a tie goes to the larger value, "no weights" the largest. An
        inner fit is made as the outer one would be on its own odors: G's gains, G1's factor and G1's loss are those of the
        flies of t and the odors left in.

        Returns:
            (lam, None for no weights; per value its left-out loss by fold and their mean).
        """
        folds = [list(f) for f in self.ctx.folds if set(f) <= set(t.odors)]
        if len(folds) < 2 or sorted(o for f in folds for o in f) != sorted(t.odors):
            raise ValueError("the target's odors are not whole folds")
        rows: Dict[Optional[float], List[float]] = {x: [] for x in (None, *sorted(LAMS, reverse=True))}
        for fold in folds:
            ti = AL.Target.make(t.flies, [o for o in t.odors if o not in set(fold)], self.gl, PARTS_READ)
            tab, phi0, od = self.table(norm, ti), self.log_factor(norm, ti), ti.odors + fold
            for lam in rows:
                w, phi = np.ones(len(self.pool.has)), phi0
                if lam is not None:
                    phi, u, _ = self._free(norm, ti, phi0, lam, control)
                    w[self.pool.has] = np.exp(u)
                rows[lam].append(left_out_loss(self._rates(tab, phi, w, od), ti, t, fold))
        best, low = None, np.inf
        for lam, x in rows.items():                               # from no weights down: only a lower loss replaces it
            if np.mean(x) < low - TIE:
                best, low = lam, float(np.mean(x))
        return best, [dict(lam=k, loss=float(np.mean(x)), by_fold=[float(y) for y in x]) for k, x in rows.items()]

    def fit(self, norm: str, rung: str, t, control: bool = False) -> dict:
        """One fit of a rung on a target, run exactly at the end; with `control` the target's odor labels are permuted: the
        gains stay the recorded labels', and for Wa, Wb and C G1's factor too.

        Returns:
            dict(gains, factor, a, lam, lam_losses, weights, c (None where the rung has none), table (the exact rates),
            loss, loss_base (at G1's factor with no weights, G's own for G1), loss_interp, table_error_hz, nit, at_bounds,
            and for Wa of recorded labels run_lobe_diff_hz).
        """
        gains = self.gains(norm, t)
        ones = np.ones(len(self.stage.glomeruli))
        r = dict(gains=gains, factor=1.0, a=None, lam=None, lam_losses=None, weights=None, c=None, nit=0)
        phi, w, z = 0.0, ones, None
        if rung == 'G1':
            phi = self._level(norm, t)
        elif rung != 'G':
            phi0 = phi = self.log_factor(norm, t)
            if rung == 'Wa':
                phi, a, nit = self._power(norm, t, phi0, control)
                w = L8.power_weights(self.profile, a, self.stage.glomeruli)
                r.update(a=float(a), nit=nit, weights={g: float(x) for g, x in zip(self.stage.glomeruli, w)
                                                       if g in self.profile})
            elif rung == 'Wb':
                lam, rows = self.choose_lam(norm, t, control)
                u = np.zeros(len(self.free))
                if lam is not None:
                    phi, u, r['nit'] = self._free(norm, t, phi0, lam, control)
                w = ones.copy()
                w[self.pool.has] = np.clip(np.exp(u), *W_BOUNDS)
                r.update(lam=lam, lam_losses=rows, weights={g: float(x) for g, x in zip(self.free, w[self.pool.has])})
            elif rung == 'C':
                z, r['nit'] = self._by_odor(norm, t, phi0)
                r['c'] = {o: float(x) for o, x in zip(t.odors, np.clip(np.exp(z), *C_BOUNDS))}
            else:
                raise ValueError(f'{rung=}')
        r['factor'] = float(np.clip(np.exp(phi), *FACTOR_BOUNDS)) if rung != 'G' else 1.0
        tab = run_terms(self.stage, norm, r)
        r.update(table=tab, loss=AL.matrix_loss(tab, t), at_bounds=self._at_bounds(r))
        T = self.table(norm, t)
        p, v = self.pool.coordinates(phi, w)
        if z is not None:
            v = v.copy()
            k = self._columns(t.odors)
            v[k] = np.log(np.maximum(1.0 + np.exp(z) * np.expm1(v[k]), MIN_RISE))
        U = T.rates(p, v)[0]
        base = 0.0 if rung in ('G', 'G1') else phi0
        r.update(loss_interp=loss_and_slope(U[:, self._columns(t.odors)], t)[0],
                 loss_base=loss_and_slope(self._rates(T, base, ones, t.odors), t)[0],
                 table_error_hz=float(np.abs(U - tab.loc[self.gl].to_numpy()).max()))
        if rung == 'Wa' and not control:
            r['run_lobe_diff_hz'] = self.lobe_difference(norm, r)
        return r

    def lobe_difference(self, norm: str, r: Mapping) -> float:
        """The largest difference (Hz) of a Wa record's exact rates from E208's `run_lobe` with its term a at the same
        ln_inhsc."""
        st = L8.stage_at(self.stage, dict(E207.NORMS[norm], ln_inhsc=self.stage.sp.ln_inhsc * r['factor']))
        x = L8.run_lobe(st, L8.LobeTerms(gains=dict(r['gains']), a=r['a']), self.context, reading='stage')
        return E207._max_diff(x, run_terms(self.stage, norm, r))

    @staticmethod
    def _at_bounds(r: Mapping) -> Dict[str, str]:
        """The fitted values at a bound: 'factor', 'a', a glomerulus of Wb's or an odor of C's, with 'low' or 'high'."""
        out = {'factor': bound_of(np.log(r['factor']), *np.log(FACTOR_BOUNDS))}
        if r['a'] is not None:
            out['a'] = bound_of(r['a'], *A_BOUNDS)
        elif r['weights'] is not None:
            out.update({g: bound_of(np.log(x), *np.log(W_BOUNDS)) for g, x in r['weights'].items()})
        out.update({o: bound_of(np.log(x), *np.log(C_BOUNDS)) for o, x in (r['c'] or {}).items()})
        return {k: v for k, v in out.items() if v}

    def fit_one(self, norm: str, rung: str, control: bool = False):
        """The fold fit that E135's `cross_fit` takes."""
        def f(t, train):
            r = self.fit(norm, rung, t, control)
            return r['table'], record_of(r)
        return f


def record_of(r: Mapping) -> dict:
    """A fit's json record: all but its table of rates."""
    return {k: v for k, v in r.items() if k != 'table'}


# ---------------------------------------------------------------------------
# the pieces

def planned_pieces() -> List[E207.Piece]:
    """The pieces in the order a lane takes them: per normalization the cross-fits, each half's fits to all 17 odors
    ('halves': C's fit, and the halves' weights), the fits to all seven flies, then the controls."""
    P = E207.Piece
    out = [P(n, r, k) for k, rungs in (('cross', MODELS), ('halves', ('G', *RUNGS)), ('all', MODELS))
           for n in E207.NORM_NAMES for r in rungs]
    m, k = E207.N_PERM, E207.PERM_CHUNK
    chunks = [tuple(range(i, min(i + k, m))) for i in range(0, m, k)]
    for n in E207.NORM_NAMES:
        out += [P(n, r, 'perm', c) for r in RUNGS for c in chunks] + [P(n, r, 'deal') for r in DEALT]
    return out


def piece_path(piece: E207.Piece) -> Path:
    return pieces_dir() / f'{piece.name}.json'


def deal_of(i: int, glomeruli: Sequence[str], seed: int = E207.SEED) -> Dict[str, str]:
    """Deal `i` of the weights: each glomerulus and the one whose weight (or count) it is dealt; the same deal in every
    fold, direction, rung and normalization."""
    g = list(glomeruli)
    k = np.random.default_rng([int(seed), DEAL_TAG, int(i)]).permutation(len(g))
    return {a: g[j] for a, j in zip(g, k)}


def dealt_record(fits: Fits, rung: str, r: Mapping, deal: Mapping[str, str]) -> dict:
    """A fit's record with its weights dealt and nothing refitted: for Wa the counted profile dealt (E208's
    `dealt_context`) at the fitted a, for Wb the fitted weights."""
    if rung == 'Wa':
        pr = L8.dealt_context(fits.context, deal).profiles[PROFILE]
        w = dict(zip(pr, L8.power_weights(pr, r['a'], list(pr))))
    else:
        w = E207.dealt(r['weights'], deal)
    return dict(r, weights={g: float(x) for g, x in w.items()})


def run_deals(fits: Fits, norm: str, rung: str, cross: Mapping, n: Optional[int] = None) -> List[dict]:
    """The cross-fit's own weights dealt to other glomeruli (`n` deals, default E207's), read on the held-out flies and
    odors."""
    c, rows = fits.ctx, []
    halves = {tuple(c.fit_t[a](list(c.odors)).flies.flies): f'{a}->{b}' for a, b in c.directions}
    for i in range(E207.N_DEAL if n is None else int(n)):
        deal = deal_of(i, fits.free)

        def one(t, train):
            fold = next(k for k, f in enumerate(c.folds) if not set(f) & set(train))
            r = cross[halves[tuple(t.flies.flies)]]['folds'][fold]
            return run_terms(fits.stage, norm, dealt_record(fits, rung, r, deal)), {}
        out = AL.cross_fit(one, c.folds, c.fit_t, c.read_t, c.directions, 1, c.seed, readings=c.readings)
        rows.append(dict(index=i, deal=deal, **E207.control_points(out)))
    return rows


def fit_halves(fits: Fits, norm: str, rung: str, targets: Optional[Mapping] = None, control: bool = False,
               n_boot: Optional[int] = None) -> Tuple[dict, dict]:
    """A rung fitted on each half's flies over all 17 odors: E135's `cross_fit` record read on the other half's flies over
    the same odors, and the one read on the fit's own half."""
    c = fits.ctx
    T = {h: make(list(c.odors)) for h, make in (targets or c.fit_t).items()}
    done = {h: fits.fit(norm, rung, t, control) for h, t in T.items()}

    def one(t, train):
        r = next(done[h] for h in T if T[h] is t)
        return r['table'], record_of(r)

    def read(read_targets):
        out = AL.cross_fit(one, [list(c.odors)], {h: (lambda train, t=t: t) for h, t in T.items()}, read_targets,
                           c.directions, c.n_boot if n_boot is None else n_boot, c.seed, readings=c.readings)
        for d in AL._directions_of(out):
            out[d]['folds'][0].pop('held_out')                    # no odor is left out here
        return out
    return read(c.read_t), read({b: c.read_t[a] for a, b in c.directions})


def run_permuted(fits: Fits, norm: str, rung: str, index: Sequence[int]) -> List[dict]:
    """The rung fitted to dendrites with permuted odor labels, by E207's convention and its permutations (`run_permuted`);
    C over all 17 odors, as its own fit."""
    if rung != 'C':
        cells = SimpleNamespace(ctx=fits.ctx, fit_one=lambda n, r: fits.fit_one(n, r, control=True))
        return E207.run_permuted(cells, norm, rung, index)
    rows = []
    for i in index:
        s = E207.permutation_seed(i)
        out, _ = fit_halves(fits, norm, rung, fits.ctx.permuted_targets(s), control=True, n_boot=1)
        rows.append(dict(index=int(i), seed=s, **E207.control_points(out)))
    return rows


def run_all_flies(fits: Fits, norm: str, rung: str) -> Dict[str, dict]:
    """The rung fitted to all seven PN flies, fold by fold and once on all 17 odors, as E207's `run_all_flies`: each fit
    with its resting rates and the factor that holds its table at the fitted model's rate scale (for step 2)."""
    c = fits.ctx
    base = E207.run_sens(fits.stage, E207.NORMS['fitted'], reading=AL.SCALE_READING)
    out = {}
    for k, train in [(str(i), fits._base.train_of(f)) for i, f in enumerate(c.folds)] + [('all', list(c.odors))]:
        r = fits.fit(norm, rung, AL.Target.make(c.pop, train, c.gl))
        rest = resting_rates(fits.stage, norm, r)[c.gl]
        out[k] = dict(held_out=[o for o in c.odors if o not in set(train)], train=train,
                      resting_hz={g: float(x) for g, x in rest.items()},
                      scale=E207.scale_factor(base, run_terms(fits.stage, norm, r, AL.SCALE_READING), c.gl, train),
                      **record_of(r))
    return out


def run_piece(fits: Fits, piece: E207.Piece) -> dict:
    n, r = piece.norm, piece.rung
    if piece.kind == 'cross':
        return dict(cross=E207.cross_record(fits.ctx.cf(fits.fit_one(n, r))))
    if piece.kind == 'halves':
        other, own = fit_halves(fits, n, r)
        return dict(other=E207.cross_record(other), own=E207.cross_record(own, tables=False))
    if piece.kind == 'all':
        return dict(fits=run_all_flies(fits, n, r))
    if piece.kind == 'perm':
        return dict(controls=run_permuted(fits, n, r, piece.index))
    cross = E207._read_json(piece_path(E207.Piece(n, r, 'cross')))
    if cross is None:
        raise FileNotFoundError(f'{piece.name} deals the weights of {E207.Piece(n, r, "cross").name}, which is not done')
    return dict(controls=run_deals(fits, n, r, cross['cross']))


# ---------------------------------------------------------------------------
# the stop rule

IDENTITY_POWERS: Tuple[float, ...] = (0.0, 0.5, 1.0, 2.0)
IDENTITY_FACTORS: Tuple[float, ...] = (1.0, 0.2, 5.0)


def model_values(fits: Fits) -> Dict[str, dict]:
    """The four ways to the model's own pool: a factor of 1, a = 0, u = 0 and c = 1, each written out."""
    st = fits.stage
    return {'factor 1': dict(factor=1.0),
            'a = 0': dict(weights=dict(zip(st.glomeruli, L8.power_weights(fits.profile, 0.0, st.glomeruli)))),
            'u = 0': dict(weights={g: float(np.exp(0.0)) for g in fits.free}), 'c = 1': dict(c=dict.fromkeys(st.odors, 1.0))}


def identities(fits: Fits, saved: Mapping[str, Mapping]) -> dict:
    """The stop rule; 'ok' false is outcome (z). No fit is made.

    - 'G': each of `model_values` through this module's run, cross-fitted at G's gains, returns E207's saved G
      (`saved`: its cross-fit's record by normalization): the held-out tables, the errors in both readings, the gains.
    - 'run_lobe': the counted weights at IDENTITY_POWERS and the factors IDENTITY_FACTORS return E208's `run_lobe` with
      LobeTerms(a) at the same ln_inhsc (each fitted a is checked with its fit).

    Beside, not part of the rule: the table against the exact run at the same points, and how far the ORN rates are from
    one time course for all, which the table rests on (both Hz).
    """
    c, st, rows = fits.ctx, fits.stage, []
    for norm, S in saved.items():
        for name, kw in model_values(fits).items():
            def one(t, train, kw=kw):
                g = fits.gains(norm, t)
                return run_pool(st, norm, g, **kw), dict(gains=g)
            out = c.cf(one)
            for d in AL._directions_of(out):
                s, x = S[d], out[d]
                t = s['table']
                want = pd.DataFrame(t['values'], index=t['glomeruli'], columns=t['odors'])
                diff = E207._max_diff(x['table'].reindex(index=want.index, columns=want.columns), want)
                pts = max(abs(x['by_reading'][rd]['point'] - s['by_reading'][rd]['point']) for rd in c.readings)
                g = max(abs(a['gains'][k] - b['gains'][k]) for a, b in zip(x['folds'], s['folds']) for k in b['gains'])
                rows.append(dict(norm=norm, at=name, direction=d, max_abs_diff_table=diff, point_diff=pts, gain_diff=g,
                                 ok=bool(diff <= E207.IDENTITY_TOL_HZ and pts <= E207.IDENTITY_TOL_POINT and g <= 1e-12)))
    t = c.fit_t[c.directions[0][0]](fits._base.train_of(c.folds[0]))
    lobe, table = [], []
    for norm in saved:
        g = fits.gains(norm, t)
        for a in IDENTITY_POWERS:
            w = L8.power_weights(fits.profile, a, st.glomeruli)
            for x in IDENTITY_FACTORS:
                r = dict(gains=g, factor=x, a=a, weights=dict(zip(st.glomeruli, w)))
                d = fits.lobe_difference(norm, r)
                lobe.append(dict(norm=norm, a=a, factor=x, max_abs_diff_hz=d, ok=bool(d <= E207.IDENTITY_TOL_HZ)))
                U = fits._rates(fits.table(norm, t), float(np.log(x)), w, st.odors)
                table.append(E207._max_diff(U, run_terms(st, norm, r).loc[fits.gl]))
    line = st.spont[None, :, None] + st.delta.to_numpy().T[:, :, None] * time_course(st.sp)[None, None, :]
    return dict(G=rows, run_lobe=lobe, ok=bool(rows and all(r['ok'] for r in rows + lobe)),
                table_against_exact_hz=max(table), one_time_course_hz=E207._max_diff(st.orn(), line))


# ---------------------------------------------------------------------------
# the score

SAME, OWN, LEFT_OUT = 'the same 17 odors, the other half', 'the same 17 odors, the fit half', 'odors left out, the other half'
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails',
    'd': 'nothing is kept: no weighting of the glomeruli in the LN pool, nor its level, adds to the measured gains on odors '
         'left out; the yardstick C gives the most that a pool of its form could reach on these flies',
    'level': "the pool's level (G1) is kept and no weighting is: the specification gives this no letter and no step 2",
    'step 2': "a weighting is kept: it takes E207's step 2 as locked (6 reads)"}


def kept(rung: Mapping, base: Mapping, permuted: Sequence[Mapping], deals: Optional[Sequence[Mapping]],
         reading: str = E207.READINGS[0], need: int = E207.MIN_EXCEEDED) -> dict:
    """E207's `kept_rule` of a rung against its baseline here (BASELINE); `deals` None for one that takes the permuted
    labels alone."""
    k = E207.kept_rule(rung, base, permuted, deals or [], reading, need)
    k['error_base'] = k.pop('error_G')
    if deals is None:
        ok = bool(k['above_permuted'] >= need) if len(permuted) == E207.N_PERM else None
        each = all(v['beyond'] for v in k['directions'].values())
        k.update(n_deals=None, above_deals=None, beyond_controls=ok,
                 kept=None if ok is None else bool(k['flies_and_odors'] and ok),
                 kept_each_direction=None if ok is None else bool(each and ok))
    return k


def fall(rung: Mapping, base: Mapping, reading: str = E207.READINGS[0]) -> Tuple[float, float]:
    """(how much lower a rung's error is than another's, one-fly units; the standard error over resampled flies)."""
    k = AL.keep_against(rung, base, reading)
    return float(k['diff']), float(k['se'])


def _row(norm: str, rung: str, read_on: str, x: Mapping, base: Mapping, G: Mapping) -> dict:
    ds = AL._directions_of(x)
    first, beside = E207.READINGS
    row = dict(norm=norm, rung=rung, read_on=read_on, error=x['by_reading'][first]['point'],
               error_beside_reading=x['by_reading'][beside]['point'],
               **{f'error_{d}': x[d]['by_reading'][first]['point'] for d in ds},
               strength=float(np.mean([x[d]['by_reading'][first]['views']['strength'] for d in ds])))
    if rung != 'G':
        (a, b), (e, f) = fall(x, base), fall(x, G)
        row.update(baseline=BASELINE[rung], fall=a, se=b, fall_from_G=e, se_from_G=f)
    return row


def controls_of(P: Mapping[str, Mapping], norm: str, rung: str) -> Tuple[List[dict], Optional[List[dict]]]:
    """(the permuted fits' rows, the deals' rows or None for a rung without deals)."""
    pm = [c for p in planned_pieces() if (p.norm, p.rung, p.kind) == (norm, rung, 'perm') for c in P[p.name]['controls']]
    return pm, P[f'{norm}_{rung}_deal']['controls'] if rung in DEALT else None


def fit_rows(P: Mapping[str, Mapping]) -> List[dict]:
    """Every fit to recorded labels: its factor, a and lam, and what is at a bound."""
    rows = []

    def add(p, flies, odors, f):
        rows.append(dict(norm=p.norm, rung=p.rung, flies=flies, odors=odors, factor=f['factor'], a=f['a'], lam=f['lam'],
                         no_weights=bool(p.rung == 'Wb' and f['lam'] is None),
                         at_bounds=' '.join(f'{k}:{v}' for k, v in f['at_bounds'].items()), loss_base=f['loss_base'],
                         loss=f['loss'], table_error_hz=f['table_error_hz'], run_lobe_diff_hz=f.get('run_lobe_diff_hz')))
    for p in planned_pieces():
        if p.rung == 'G' or p.kind in ('perm', 'deal'):
            continue
        rec = P[p.name]
        if p.kind == 'all':
            for k, f in rec['fits'].items():
                add(p, 'all seven', 'all 17' if k == 'all' else f'without fold {k}', f)
        else:
            x = rec['cross' if p.kind == 'cross' else 'other']
            for d in AL._directions_of(x):
                for k, f in enumerate(x[d]['folds']):
                    add(p, d.split('->')[0], f'without fold {k}' if p.kind == 'cross' else 'all 17', f)
    return rows


def score(P: Mapping[str, Mapping], G: Mapping[str, Mapping], profile: Mapping[str, float], n_deals: int = N_DEALS_RHO
          ) -> Tuple[dict, Dict[str, List[dict]]]:
    """The score on every piece's record (pure).

    Args:
        P: the pieces' records by name.
        G: per normalization E207's saved G: dict(cross, fits).
        profile: the counted ORN->LN synapses by glomerulus.

    Returns:
        (the record, {'rungs', 'fits', 'weights', 'odors', 'resting': rows}).
    """
    first, beside = E207.READINGS
    rungs, weights, odors, rest, K, order, yard = [], [], [], [], {}, {}, {}
    mean = float(np.mean(list(profile.values())))
    for n in E207.NORM_NAMES:
        X = {'G': G[n]['cross'], **{r: P[f'{n}_{r}_cross']['cross'] for r in MODELS}}
        for r, x in X.items():
            row = _row(n, r, LEFT_OUT, x, X.get(BASELINE.get(r)), X['G'])
            if r != 'G':
                pm, dl = controls_of(P, n, r)
                K[(n, r)] = k = {rd: kept(x, X[BASELINE[r]], pm, dl, rd) for rd in E207.READINGS}
                row.update({c: k[first][c] for c in ('flies_and_odors', 'above_permuted', 'above_deals', 'kept',
                                                     'kept_each_direction')}, kept_beside_reading=k[beside]['kept'])
            rungs.append(row)
        for key, words in (('other', SAME), ('own', OWN)):
            Y = {r: P[f'{n}_{r}_halves'][key] for r in ('G', *RUNGS)}
            for r, y in Y.items():
                row = _row(n, r, words, y, Y.get(BASELINE.get(r)), Y['G'])
                if (r, key) == ('C', 'other'):
                    row['above_permuted'] = kept(y, Y['G1'], controls_of(P, n, r)[0], None)['above_permuted']
                    yard[n] = {k: row[k] for k in ('error', 'fall', 'se', 'fall_from_G', 'se_from_G', 'above_permuted')}
                elif r == 'C':
                    yard[n].update(fall_on_fit_half=row['fall'], se_on_fit_half=row['se'])
                rungs.append(row)
        fa = {r: P[f'{n}_{r}_all']['fits']['all'] for r in MODELS}
        half = {r: {d.split('->')[0]: P[f'{n}_{r}_halves']['other'][d]['folds'][0]
                    for d in AL._directions_of(P[f'{n}_{r}_halves']['other'])} for r in ('Wb', 'C')}
        hs = list(half['Wb'])
        wb = fa['Wb']['weights']
        count = {g: float(profile[g]) / mean for g in wb}
        weights += [dict(norm=n, glomerulus=g, weight=w, **{f'weight_{h}': half['Wb'][h]['weights'][g] for h in hs},
                         counted_over_mean=count[g], weight_Wa=fa['Wa']['weights'][g],
                         at_bound=fa['Wb']['at_bounds'].get(g, '')) for g, w in wb.items()]
        order[n] = dict(between_halves=E207.published_order(half['Wb'][hs[0]]['weights'], half['Wb'][hs[1]]['weights'],
                                                            n_deals),
                        with_counted=E207.published_order(wb, count, n_deals))
        odors += [dict(norm=n, odor=o, **{f'c_{h}': half['C'][h]['c'][o] for h in hs},
                       **{f'at_bound_{h}': half['C'][h]['at_bounds'].get(o, '') for h in hs}) for o in half['C'][hs[0]]['c']]
        rest += [dict(norm=n, rung=r, glomerulus=g, resting_hz=x)
                 for r, f in (('G', G[n]['fits']['all']), *fa.items()) for g, x in f['resting_hz'].items()]
    fr = fit_rows(P)
    main = {k: v[first] for k, v in K.items()}
    lobe = max(r['run_lobe_diff_hz'] for r in fr if r['rung'] == 'Wa')
    rec = dict(kept={f'{n}_{r}': v for (n, r), v in K.items()}, yardstick=yard, weights_rho=order,
               rules_differ=[f'{n}_{r}' for (n, r), v in main.items() if v['kept'] != v['kept_each_direction']],
               readings_differ=[f'{n}_{r}' for (n, r), v in K.items() if v[first]['kept'] != v[beside]['kept']],
               run_lobe_at_fitted_a=dict(max_abs_diff_hz=lobe, ok=bool(lobe <= E207.IDENTITY_TOL_HZ)),
               largest_table_error_hz=max(r['table_error_hz'] for r in fr),
               at_bounds=[r for r in fr if r['at_bounds']],
               step2_choice=E207.step2_choice({k: v for k, v in main.items() if k[1] in DEALT}),
               outcome=outcome_of(bool(lobe <= E207.IDENTITY_TOL_HZ), {k: v['kept'] for k, v in main.items()}), rows=rungs)
    return rec, dict(rungs=rungs, fits=fr, weights=weights, odors=odors, resting=rest)


def outcome_of(identity_ok: bool, verdicts: Mapping[Tuple[str, str], Optional[bool]]) -> dict:
    """The outcome (pure): 'z' where an identity fails, 'step 2' where a weighting is kept, 'level' where G1 alone is, 'd'
    where nothing is; None while a control is missing."""
    if not identity_ok:
        x = 'z'
    elif any(v is None for v in verdicts.values()):
        return dict(letter=None, words='a control is missing')
    elif any(v for (_, r), v in verdicts.items() if r in DEALT):
        x = 'step 2'
    else:
        x = 'level' if any(verdicts.values()) else 'd'
    return dict(letter=x, words=OUTCOMES[x])


def diagnostic_rows(stage, records: Mapping[Tuple[str, str], Mapping]) -> List[dict]:
    """Beside, not of record: the rungs' fits to all seven flies and all 17 odors (`records`, by normalization and rung)
    read on the 24 diagnostic odors as E207's `diagnostic_errors` reads its own. C is not read: its factors belong to
    megamat's odors."""
    from experiments import E200_diagnostic_odors_pn_stage as E200
    lock = E200.require_lock(final=True)
    E200.require_identity(lock)
    diag = E200.diag_stimuli(lock)
    st = AL.stage_on_input(stage, E200.combined_input(diag))
    spec = {k: v for k, v in E200.step1_readings(diag).items() if k in E207.DIAG_READINGS}
    pops, _ = E200.step1_populations(spec, diag)
    halves = lock['inventory']['summary']['halves']['pn_dendrite']
    sides = {rd: E200.Sides(pops[rd], halves, s['odors'], E200.reading_of(s['glomeruli'])) for rd, s in spec.items()}
    rows = []
    for (n, r), f in records.items():
        U = run_terms(st, n, f)
        rows += [dict(norm=n, rung=r, reading=rd, half=h, strength=v['strength'], matrix=v['matrix'])
                 for rd, sd in sides.items() for h, v in E200.table_errors(U, sd, E200.t_seeds()).items()]
    return rows


# ---------------------------------------------------------------------------
# the lock

DEPARTURE = ("The specification asks for an `amendments.a1` block in experiments/E207_lock.json. This file stands in for it. "
             "E207's lock_core_sha256 covers every entry of its lock but five, so a new block changes it, and E207's code would "
             "then refuse its own scored records (step 0, step 1 and the score). Leaving the block out of that hash would have "
             "loosened a scored experiment's check afterwards. Ruled by hal's queue session, 2026-12-31: a1 has its own lock, "
             "and E207's module and lock stay as they are.")

DEFINITIONS: Dict[str, str] = {
    'pool': "the LN pool's drive is the mean over the stage's 54 glomeruli of w_g x the ORN rate (E208's weighted_mean), into "
            "E135's ln_layer_mean and E207's pn_layer_sens with s = 1 and q = 0; the model has w_g = 1",
    'G': "E207's rung, as saved", 'G1': "G with olfsysm's ln_inhsc times one fitted factor, 1/20 to 20",
    'Wa': "G1 with w = E208's power_weights of the counted ORN->LN synapses (male CNS, E209's table) to a power a, 0 to 2",
    'Wb': 'G1 with w_g = exp(u_g) for the 36 glomeruli with megamat input, |u_g| <= ln 4, the others at 1; the fit minimizes '
          "loss / (G1's fitted loss) + lam x mean(u_g^2)",
    'C': "the yardstick, never a model and never carried on: G1 with the pool's mean m_pre + c_o x (m_o(t) - m_pre), 0.25 <= "
         "c_o <= 4, 17 numbers, fitted on a half's flies over all 17 odors and read on the other half's over the same odors",
    'kept': "the held-out matrix error, the mean of the two directions, is under the baseline's (G for G1, G1 for Wa and Wb) "
            'by more than 2 standard errors of the paired difference over 200 resamplings of the flies, with no rise in either '
            'direction, and the fall is above that of at least 19 of 20 fits to permuted odor labels and, for Wa and Wb, of 19 '
            'of 20 deals of the weights',
}

CHOICES: Dict[str, str] = {
    'one factor, fitted with the weights': "Wa's 2 numbers and Wb's fit include G1's factor, fitted together with a or u from "
                                           "G1's own fit; C's 17 numbers do not: its factor is G1's, fitted to the same flies "
                                           'and odors',
    'the factor in the controls': "in a fit to permuted labels Wa, Wb and C hold the factor that rung G1 has on the same flies "
                                  "and odors with the recorded labels, so that a = 0, u = 0 or c = 1 is the baseline; G1's own "
                                  'control refits the factor, which is all it has',
    "lam's inner fits": "each leaves out one of the outer fit's own folds and is made as the outer one would be on the odors "
                        "left: G's gains, G1's factor and G1's loss are measured on the fit half's flies and those odors, so "
                        'the odors left out enter nothing. A fit to all 17 odors leaves out each of the six folds',
    'the left-out loss': "the root mean square over the fold's odors of the fit flies' mean dendrites less the prediction, "
                         "through the affine curve of the inner fit's own odors (E135's fold_map), in the outer fit's one-fly "
                         'units; "no weights" counts as the largest lam; within 1e-9 is a tie',
    'the routine': "L-BFGS-B as E207's, one start (G1's fit), with exact slopes; the one-dimensional fits by E207's scan and "
                   'bounded search; Wa from the best of a 41 x 21 scan and from G1, the lower of the two',
    'the table': "the ORN layer is linear and the factor is a scale of the pool's mean, so every rung's rates depend on two "
                 'numbers per odor: 25 x 25 knots, cubic splines, the exact run at the end; fits.csv gives the largest '
                 'difference (Hz) of each',
    'deals': 'one permutation of the 36 glomeruli per deal, the same for every fold, direction, rung and normalization',
    "the halves' weights": 'from the fits to each half over all 17 odors, the setting in which C is read',
    'p of a correlation': 'the share of 10,000 deals with a Spearman correlation at least as high (one-sided)',
    'the diagnostic odors': "C is not read there: its factors belong to megamat's odors",
    'G1 alone kept': "the specification gives it no letter; it is named 'level', with no step 2",
    'what the dendrites say of w': "the weights enter only through the pool's level before the odor and its rise with each of "
                                   "17 odors: 18 numbers for Wb's 36 weights, so the ridge decides the rest, and a single "
                                   "glomerulus's weight is a reading of the fit, not a measurement",
}

RULINGS: Dict[str, str] = {
    'C': "viki, 2026-12-31 15:05: C stays, as a bound only (an inversion beside permuted-label controls), never a model, never "
         "carried on and never 'kept'"}


def locked_constants() -> dict:
    return E207._js(dict(
        rungs=RUNGS, baseline=BASELINE, dealt=DEALT, norms=E207.NORMS, factor_bounds=FACTOR_BOUNDS, a_bounds=A_BOUNDS,
        w_bounds=W_BOUNDS, c_bounds=C_BOUNDS, lams=LAMS, tie=TIE, deal_tag=DEAL_TAG, perm_tag=E207.PERM_TAG,
        n_perm=E207.N_PERM, n_deal=E207.N_DEAL, min_exceeded=E207.MIN_EXCEEDED, seed=E207.SEED,
        keep_se_mult=AL.KEEP_SE_MULT, n_boot_keep=AL.N_BOOT_KEEP, readings=E207.READINGS, fit_maxiter=E207.FIT_MAXITER,
        at_bound=E207.AT_BOUND, n_deals_rho=N_DEALS_RHO, table=dict(knots=[N_P, N_V], start_s=TABLE_START_S,
                                                                   min_rise=MIN_RISE), n_scan=N_SCAN,
        tolerances=dict(hz=E207.IDENTITY_TOL_HZ, point=E207.IDENTITY_TOL_POINT),
        identity=dict(powers=IDENTITY_POWERS, factors=IDENTITY_FACTORS), counted_sha256=L8.COUNTED_SHA256, bar=E207.BAR))


def input_files() -> Dict[str, Path]:
    """The records that a1 rests on, by the name the lock gives them."""
    d, e = E207.out_dir(), f'results/{E207.EXPERIMENT}'
    names = ['step0.json', E207.STAGE_FILE, 'step1_score.json',
             *(f'step1/{n}_G_{k}.json' for n in E207.NORM_NAMES for k in ('cross', 'all'))]
    return {**{f'{e}/{x}': d / x for x in names}, 'experiments/E135_lock.json': AL.LOCK_COPY}


def lock_contents() -> dict:
    """The lock: the specification by its sha256, E207's lock by its two, the constants, the definitions, the choices, the
    records it rests on, the counted profile."""
    e = E207.require_lock()
    stage = E207.load_stage(e)
    pr = L8.counted_profiles(L8.counted_table(), input_names(stage))[PROFILE]
    return E207._js(dict(
        experiment=E207.EXPERIMENT, amendment='a1', status=E207.STATUS_FINAL, script=SCRIPT, planner=PLANNER,
        spec=dict(file=SPEC_FILE, sha256=E207._sha256(E207.shared_file(SPEC_FILE))), departure=DEPARTURE,
        e207_lock=dict(file='experiments/E207_lock.json', sha256=e['sha256'], core_sha256=E207.lock_core_sha(e)),
        constants=locked_constants(), definitions=DEFINITIONS, choices=CHOICES, rulings=RULINGS, outcomes=OUTCOMES,
        glomeruli=e['glomeruli'], input_glomeruli=list(pr), counted=pr, halves=e['halves'], folds=e['folds'],
        directions=e['directions'], inputs_sha256={k: E207._sha256(p) for k, p in input_files().items()},
        after="a kept Wa or Wb takes E207's step 2 as locked (6 reads), and step 3 only as a candidate (bar 0.063 one-fly "
              "units); changes no verdict of E207's rungs S, Q and H; E208's lock is untouched and does not wait",
        concentrations='megamat is at 10^-3 on both sides; no number involves paa, euc or -aPine',
        time=E207._now(), host=E207._host()))


def has_records() -> bool:
    return (a1_dir() / 'identity.json').exists() or any(pieces_dir().glob('*.json'))


def write_lock() -> dict:
    """The lock written to experiments/E207_a1_lock.json, to commit and push before any fit; refused once a record of a1
    exists."""
    if has_records():
        raise RuntimeError("a1's records exist: its lock is not written again")
    rec = lock_contents()
    if rec['spec']['sha256'] != SPEC_SHA256:
        raise RuntimeError(f'{SPEC_FILE} is not the specification this code was written to')
    E207._write_json(LOCK_COPY, rec)
    print(f'{LOCK_COPY.name}: sha256 {E207._sha256(LOCK_COPY)}; commit it, then --part copy-lock', flush=True)
    return rec


def committed_lock(check_git: bool = True) -> dict:
    """The committed lock, final, its constants the code's; PermissionError or ValueError otherwise."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists() or (check_git and not R._committed(LOCK_COPY)):
        raise PermissionError(f'{LOCK_COPY.name} is not there, or not committed (or has uncommitted changes)')
    lock = json.loads(LOCK_COPY.read_text())
    if lock.get('status') != E207.STATUS_FINAL:
        raise PermissionError(f"{LOCK_COPY.name} is a {lock.get('status')}: no part runs under it")
    a, b = lock.get('constants') or {}, locked_constants()
    bad = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")
    return lock


def copy_lock(check_git: bool = True) -> str:
    """The committed lock's bytes to results/.../a1/lock.json; another lock there is not replaced once a record exists."""
    committed_lock(check_git)
    p = a1_dir() / LOCK_NAME
    if p.exists() and p.read_bytes() != LOCK_COPY.read_bytes() and has_records():
        raise PermissionError(f'records exist under {p}: not replaced')
    E207._write_text(p, LOCK_COPY.read_text())
    return E207._sha256(p)


def require_lock(check_git: bool = True) -> Tuple[dict, dict]:
    """(a1's lock with its 'sha256', E207's): a1's committed and copied, and the specification, E207's lock (itself
    committed and copied, `E207.require_lock`) and the records that a1 rests on the ones it names. PermissionError
    otherwise."""
    lock = committed_lock(check_git)
    p = a1_dir() / LOCK_NAME
    if not p.exists() or p.read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{p} is not {LOCK_COPY.name}: run --part copy-lock')
    if E207._sha256(E207.shared_file(SPEC_FILE)) != lock['spec']['sha256']:
        raise PermissionError(f"{SPEC_FILE} is not the lock's")
    e = E207.require_lock(check_git)
    if (e['sha256'], E207.lock_core_sha(e)) != (lock['e207_lock']['sha256'], lock['e207_lock']['core_sha256']):
        raise PermissionError("E207's lock is not the one that a1's names")
    bad = [k for k, q in input_files().items() if not q.exists() or E207._sha256(q) != lock['inputs_sha256'].get(k)]
    if bad:
        raise PermissionError(f"not the records that a1's lock names: {bad}")
    return dict(lock, sha256=E207._sha256(LOCK_COPY)), e


def require_ready(part: str) -> Tuple[dict, dict]:
    """What a part that writes a record needs: both locks (`require_lock`), the read path without uncommitted changes, and
    after the identity its record, passed, under this lock."""
    lock, e = require_lock()
    dirty = E207.dirty_files(CODE_FILES)
    if dirty:
        raise PermissionError(f'the checkout has uncommitted changes to the read path; commit them first:\n{dirty}')
    if part != 'identity':
        rec = E207._read_json(a1_dir() / 'identity.json')
        if rec is None or rec.get('lock_sha256') != lock['sha256']:
            raise PermissionError('the identities have not run under this lock (--part identity)')
        if rec.get('ok') is not True:
            raise PermissionError('an identity failed: outcome (z), nothing further runs')
    return lock, e


def run_record(lock: Mapping, e207_lock: Mapping, t0: float) -> dict:
    """E207's `run_record` with a1's script and lock; E207's lock beside."""
    r = E207.run_record(e207_lock, t0)
    r.update(script=SCRIPT, e207_lock_sha256=r.pop('lock_sha256'), e207_lock_core_sha256=r.pop('lock_core_sha256'),
             lock_sha256=lock.get('sha256'))
    return r


def _provenance(part: str, rec: Mapping) -> None:
    p = a1_dir() / 'provenance.json'
    cur = E207._read_json(p) or dict(script=SCRIPT, parts={})
    cur['parts'][part] = rec
    E207._write_json(p, cur)


# ---------------------------------------------------------------------------
# the parts

def make_fits(e207_lock: Mapping, lock: Optional[Mapping] = None) -> Fits:
    """The fits on step 0's stage and E135's flies, with the counted profile (the lock's, where one is given)."""
    stage = E207.load_stage(e207_lock)
    pr = L8.counted_profiles(L8.counted_table(), input_names(stage))[PROFILE]
    if lock is not None and pr != lock['counted']:
        raise RuntimeError("the counted profile is not the lock's")
    return Fits(E207.step1_context(stage, E207.lock_e135(e207_lock)), pr, E207.local_dir('a1_tables'))


def saved_G() -> Dict[str, dict]:
    """E207's saved G by normalization: dict(cross, fits)."""
    d = E207.out_dir() / 'step1'
    return {n: dict(cross=E207._read_json(d / f'{n}_G_cross.json')['cross'],
                    fits=E207._read_json(d / f'{n}_G_all.json')['fits']) for n in E207.NORM_NAMES}


def part_identity(dry: bool = False) -> dict:
    """The stop rule (`identities`), of record in identity.json; with `dry` no a1 lock is asked for and the record goes to
    this host's outputs/ folder."""
    t0 = time.time()
    lock, e = ({}, E207.require_lock()) if dry else require_ready('identity')
    rec = identities(make_fits(e, None if dry else lock), {n: g['cross'] for n, g in saved_G().items()})
    rec.update(dry=bool(dry), **run_record(lock, e, t0))
    p = E207.local_dir('a1_identity_dry') / 'identity.json' if dry else a1_dir() / 'identity.json'
    E207._write_json(p, rec)
    if not dry:
        _provenance('identity', run_record(lock, e, t0))
    print(f"{LABEL} identity{' (dry)' if dry else ''}: {'pass' if rec['ok'] else 'FAIL: outcome (z)'}; against E207's saved G, "
          f"largest difference {max(r['max_abs_diff_table'] for r in rec['G']):g} (the held-out tables' units) and "
          f"{max(r['point_diff'] for r in rec['G']):g} one-fly units over {len(rec['G'])} checks; against E208's run_lobe "
          f"{max(r['max_abs_diff_hz'] for r in rec['run_lobe']):g} Hz over {len(rec['run_lobe'])}; the table against the exact "
          f"run {rec['table_against_exact_hz']:.3g} Hz; {rec['seconds']:.0f} s; {p}", flush=True)
    return rec


def piece_done(piece: E207.Piece, lock: Mapping) -> bool:
    """Whether a piece's record stands; RuntimeError where one was made under another lock."""
    rec = E207._read_json(piece_path(piece))
    if rec is not None and rec.get('lock_sha256') != lock['sha256']:
        raise RuntimeError(f'{piece_path(piece)} was made under another lock: move it away first')
    return rec is not None


def part_fit(lane: str, only: Optional[Sequence[str]] = None, reclaim: bool = False) -> int:
    """A lane of the fits: takes, one at a time and by claim, the pieces no other lane has (`only`: those whose name holds
    one of the strings), until none it can run is left. A finished piece is its json; a deal waits for its rung's
    cross-fit. Returns how many it ran."""
    from experiments import E134_population_baseline as E134R
    lock, e = require_ready('fit')
    pieces = [p for p in planned_pieces() if not only or any(x in p.name for x in only)]
    fits, n, progress = None, 0, True
    while progress:
        progress = False
        for p in pieces:
            if piece_done(p, lock) or (p.kind == 'deal' and not piece_done(E207.Piece(p.norm, p.rung, 'cross'), lock)):
                continue
            if not E134R.claim(p.name, lane, reclaim=reclaim, root=a1_dir()):
                continue
            t0 = time.time()
            try:
                if fits is None:
                    fits = make_fits(e, lock)
                rec = dict(piece=p.name, norm=p.norm, rung=p.rung, kind=p.kind, index=list(p.index), lane=lane,
                           **run_piece(fits, p), **run_record(lock, e, t0))
                E207._write_json(piece_path(p), rec)
            except BaseException:
                E134R.release(p.name, root=a1_dir())
                raise
            n, progress = n + 1, True
            print(f"{E207._now()} {LABEL}: {p.name}, {rec['seconds']:.0f} s", flush=True)
    left = [p.name for p in pieces if not piece_path(p).exists()]
    print(f"{LABEL}, lane {lane}: {n} pieces run; {len(left)} of {len(pieces)} not done"
          f"{': ' + ', '.join(left) if left else ''}", flush=True)
    return n


def part_score() -> dict:
    """The score, once every piece is done, with every rung on the diagnostic odors beside."""
    t0 = time.time()
    lock, e = require_ready('score')
    left = [p.name for p in planned_pieces() if not piece_done(p, lock)]
    if left:
        raise RuntimeError(f'{len(left)} pieces to run: {left}')
    P, G = {p.name: E207._read_json(piece_path(p)) for p in planned_pieces()}, saved_G()
    rec, tables = score(P, G, lock['counted'])
    fits = {(n, r): dict(gains=G[n]['fits']['all']['gains'], factor=1.0) if r == 'G' else P[f'{n}_{r}_all']['fits']['all']
            for n in E207.NORM_NAMES for r in ('G', *MODELS)}
    tables['diagnostics'] = diagnostic_rows(E207.load_stage(e), fits)
    rec['diagnostics_words'] = ('diagnostics.csv: beside, not of record; strength and matrix errors in one-fly units on 24 weak '
                                'diagnostic odors, to which nothing is fitted; C is not read there')
    rec.update(run_record(lock, e, t0))
    for k, rows in tables.items():
        E207._write_csv(a1_dir() / f'{k}.csv', pd.DataFrame(rows))
    E207._write_json(a1_dir() / 'score.json', rec)
    _provenance('score', run_record(lock, e, t0))
    print(pd.DataFrame(tables['rungs']).to_string(index=False), flush=True)
    print(f"{LABEL}: outcome {rec['outcome']}; C {rec['yardstick']}; Wb's weights {rec['weights_rho']}; "
          f"{len(rec['at_bounds'])} fits with a value at a bound (fits.csv)", flush=True)
    return rec


def part_list() -> List[dict]:
    """The pieces done, claimed and open."""
    lock, _ = require_lock()
    rows = []
    for p in planned_pieces():
        claim = E207._read_json(a1_dir() / 'claims' / p.name / 'claim.json')
        rows.append(dict(piece=p.name, state='done' if piece_done(p, lock) else 'claimed' if claim else 'open',
                         lane=(claim or {}).get('lane', ''), since=(claim or {}).get('time', '')))
    df = pd.DataFrame(rows)
    ident = E207._read_json(a1_dir() / 'identity.json') or {}
    print(df[df.state != 'done'].to_string(index=False) if (df.state != 'done').any() else 'every piece is done')
    print(f"{LABEL}: identities {ident.get('ok', 'not run')}; pieces {df.state.value_counts().to_dict()}; score "
          f"{'done' if (a1_dir() / 'score.json').exists() else 'not made'}", flush=True)
    return rows


PARTS: Tuple[str, ...] = ('lock', 'copy-lock', 'identity', 'fit', 'score', 'list')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--lane', default=None, help="'<host>-<n>', for --part fit")
    ap.add_argument('--pieces', nargs='*', default=None, help='--part fit: only the pieces whose name holds one of these '
                                                              '(e.g. fitted_Wb, perm)')
    ap.add_argument('--reclaim', action='store_true', help="take claims whose lane has died (never a running one's)")
    ap.add_argument('--dry', action='store_true', help='--part identity: no lock needed, the record to outputs/ only')
    a = ap.parse_args(argv)
    if a.part == 'fit' and not a.lane:
        ap.error('--part fit needs --lane')
    if a.dry and a.part != 'identity':
        ap.error("--dry is the identity's")
    if a.part == 'lock':
        write_lock()
    elif a.part == 'copy-lock':
        print(f'{a1_dir() / LOCK_NAME}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'identity':
        part_identity(a.dry)
    elif a.part == 'fit':
        part_fit(a.lane, a.pieces, a.reclaim)
    else:
        {'score': part_score, 'list': part_list}[a.part]()


if __name__ == '__main__':
    main()

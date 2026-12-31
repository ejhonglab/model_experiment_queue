#!/usr/bin/env python3
"""E207, a sensitivity to lateral inhibition per glomerulus at the antennal lobe's stage, at the ORN terminals and at
the PN dendrites, fitted and set from the published values, held to the recorded PN dendrites (experiment_priorities.md
E207; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 10:42; the planner's text in the
shared directory's notes/dec31_feedforward_planner.md; code by atlas's Opus code subagent).

The two forms, on E135's port of olfsysm's ORN, LN and PN layers (`pn_layer_sens`). L(t) is the model's own lateral
signal, 0.25 inhA + 0.75 inhB (olfsysm's two inhibition traces, from the summed recorded input):

    dPN_g = -PN_g + spont_g + 200 tanh((drive_g + offset) tanhsc / 200 x inhsc / (inhadd + s_g L)) - q_g L

- presynaptic: s_g on the lateral signal in the divisor of PN g's drive; the model has s_g = 1; 0 <= s_g <= 4;
- postsynaptic: q_g L subtracted from PN g's rate after its curve; the model has q_g = 0; 0 <= q_g <= Q_MAX.

At s = 1 and q = 0 it is E135's `pn_layer`, bit for bit. No olfsysm change: a rung enters the model as a table of PN
rates (olfsysm's `pn_rates`, E135's route 1).

The rungs, on E135's 28 shared glomeruli, each at the family's and at the fitted model's normalization (NORMS): G,
E135's measured gains; S, G with s_g fitted; Q, G with q_g fitted; H, G with the published values as s_g and one scale
fitted, off until the lab's table of the values behind Hong and Wilson 2015's figures 5 and 8 is supplied
(`published_path`, `published_values`: the file and its columns; no value is read off a figure or filled in here).

Steps:
0. `part_step0`: the identities (`identities`) and, from recordings alone, the terminals against Hallem's rates
   (`terminals_against_hallem`). An identity that fails is outcome (z) and nothing further runs.
1. `part_step1`: the pieces (`planned_pieces`; one json each, by claims, over any number of processes and hosts), each
   on the PN stage alone: the rungs cross-fitted by E135's `cross_fit` (its seeded halves of the seven PN flies, its six
   odor folds), 20 fits to dendrites with permuted odor labels, 20 deals of the fitted values to other glomeruli, and
   the fits to all seven flies that step 2's tables need. `part_step1_score`: "kept" (`kept_rule`), the order test on
   the named extremes (`order_test`), the values listed. `part_diagnostics`: every rung read on the diagnostic odors,
   beside.
2. Only for a kept rung: 6 reads of megamat at the fitted model's calyx (`step2_rows`; E142's hold of A1).
3. Only for a candidate: 60 reads at most (`step3_rows`): megamat on T's wirings and the held-out panels.

The control / kiwi mixture input has a setting of its own in the lock ('mixtures_panel', `mixtures_allowed`), on since
Tom's answer of 2026-12-31 11:29; with it off no part lists, runs or scores a read of that panel.

Files, in the shared directory's results/E207_antennal_lobe_sensitivity/: lock.json (the committed lock's bytes,
`--part copy-lock`), stage_megamat.json (the port's inputs, so that step 1 needs no olfsysm build), step0.json,
terminals_hallem.csv, step1/<piece>.json, step1_score.json, step1_rungs.csv, step1_values.csv, diagnostics.json and
.csv, runs_<host>_<lane>.csv, provenance_reads_<host>_<lane>.json, score.json, variants.csv. The reads' outputs are in
outputs/E207_antennal_lobe_sensitivity/reads/ and in the archive.

Usage (from the repository root, with -m; the lock committed and this checkout's read path clean):
    PY="nice -n 10 ./venv/bin/python -u -m experiments.E207_antennal_lobe_sensitivity"
    export OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 OPENBLAS_NUM_THREADS=17     # step 0 and the reads (olfsysm)
    export OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2 OPENBLAS_NUM_THREADS=2        # step 1 (numpy, one core a lane)
    $PY --part copy-lock
    $PY --part step0                       # one olfsysm build of the family (~22 GB, a few minutes)
    $PY --part step1 --lane hal-1          # any number of lanes (~1 GB each); each takes the pieces no other has
                                           # claimed; a last lane after the others takes deals left waiting
    $PY --part step1-score
    $PY --part diagnostics
    $PY --part list                        # what is done, claimed and open, and the reads the gates allow
    $PY --part read --lane hal-1           # steps 2 and 3, by claims; only what the gates allow
    $PY --part score
    $PY --part variants
    $PY --part step0 --dry                 # the identities on the port alone: no olfsysm build, nothing written
                                           # to the shared directory
"""
from __future__ import annotations

import argparse
import dataclasses
import gc
import hashlib
import json
import os
import socket
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

from experiments import E135_antennal_lobe_dendrites as AL
from kcq import harness as H

EXPERIMENT = 'E207_antennal_lobe_sensitivity'
SCRIPT = 'experiments/E207_antennal_lobe_sensitivity.py'
LABEL = 'E207'
LOCK_COPY = H.HERE / 'experiments' / 'E207_lock.json'
LOCK_NAME = 'lock.json'
STATUS_FINAL = 'final'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 10:42'
ENTRY_FILE = 'notes/dec31_feedforward_entries.txt'
E135 = 'E135_antennal_lobe_dendrites'

# ---------------------------------------------------------------------------
# the constants the lock holds (`check_lock`)

# the two normalizations: the family's (olfsysm's defaults) and the fitted model's (E136's arm A1 at the point of its
# verdict, as E142's `a1_point` gives it; step 0 checks the values)
NORMS: Dict[str, Dict[str, float]] = {
    'family': dict(pn_inhadd=31.4088, pn_inhsc=368.6631),
    'fitted': dict(pn_inhadd=1017.3029960275284, pn_inhsc=598.8538286521416),
}
NORM_NAMES: Tuple[str, ...] = tuple(NORMS)
RUNGS: Tuple[str, ...] = ('G', 'S', 'Q', 'H')
FITTED_RUNGS: Tuple[str, ...] = ('S', 'Q')
WHICH: Dict[str, str] = {'S': 's', 'Q': 'q', 'H': 's'}         # the value a rung sets
MODEL_VALUE: Dict[str, float] = {'s': 1.0, 'q': 0.0}
S_BOUNDS: Tuple[float, float] = (0.0, 4.0)
Q_MAX = 0.05
Q_BOUNDS: Tuple[float, float] = (0.0, Q_MAX)
BOUNDS: Dict[str, Tuple[float, float]] = {'s': S_BOUNDS, 'q': Q_BOUNDS}
N_GRID = 81
GRID_BASE = 9.0                 # the grid is (9^p - 1) / 8 of the bound, p uniform on [0, 1]: s = 1 is its middle knot
FIT_EPS = 1e-5
FIT_MAXITER = 200
AT_BOUND = 1e-3                 # a value whose grid position is within this of an end is at a bound
N_PERM = 20
N_DEAL = 20
MIN_EXCEEDED = 19
PERM_CHUNK = 5
PERM_TAG, DEAL_TAG, ORDER_TAG, HALLEM_TAG = 2071, 2072, 2073, 2074
READINGS: Tuple[str, ...] = (AL.KEEP_READING, AL.BESIDE_READING)
SEED = AL.SEED

IDENTITY_TOL_HZ = 1e-9          # the port against itself and against E135's saved tables (bit for bit where it holds)
IDENTITY_TOL_POINT = 1e-9       # E135's held-out errors of record
IDENTITY_TOL_RUN_HZ = 1e-6      # the port against the fitted model's saved run (E135's ROUTE1_TOL_HZ)
IDENTITY_TOL_RECORD = 0.0005    # E200's IDENTITY_TOL: half the last digit of the entry's table

# the order test: the named extremes and what the literature says of each
ORDER: Tuple[Tuple[str, str, Tuple[str, ...], Tuple[str, ...], str], ...] = (
    ('V none', 'low', ('V',), (), 'Root et al. 2008'),
    ('DC4 low', 'low', ('DC4',), (), 'Hong and Wilson 2015'),
    ('VA3 high', 'high', ('VA3',), (), 'Hong and Wilson 2015'),
    ('VM7 above DL5', 'above', ('VM7d', 'VM7v'), ('DL5',), 'Olsen et al. 2010'),
)
N_ORDER = 10000
ORDER_ALPHA = 0.05
N_HALLEM_PERM = 1000
N_HALLEM_BOOT = 1000
HALLEM_ALPHA = 0.05
HALLEM_MIN_ODORS = 8

# rung H's table, relative to the shared directory, and its columns
PUBLISHED_FILE = 'data/hong_wilson_2015_sensitivity/glomerulus_sensitivity.csv'
PUBLISHED_COLUMNS: Dict[str, str] = {
    'glomerulus': "the glomerulus, named as the model names it (e.g. 'VM7d', 'DM1'); one row each",
    'sensitivity': "the glomerulus's sensitivity to LN activation as published (0 none; higher is more sensitive), "
                   "finite and not negative, every row in the same unit",
    'source': "where the value is from: the paper's figure and panel or its data file, and who supplied it",
}
PUBLISHED_OPTIONAL: Dict[str, str] = {'n': 'recordings behind the value', 'sem': 'its standard error',
                                      'units': "the value's unit"}
PUBLISHED_MIN_SHARED = 10

# steps 2 and 3
PANEL = 'megamat'
MIXTURES = 'mixtures'
FAMILY_WIRINGS_S: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = FAMILY_WIRINGS_S + T_WIRINGS
STEP2_WIRINGS: Tuple[str, ...] = ('real', 'M1')
PANELS: Tuple[str, ...] = ('validation2', MIXTURES, 'apl16')
BASE = 'base'
PERM_SUFFIX = '_perm'
STEP2_BUDGET = 6
STEP3_BUDGET = 60
BAR = 0.063                     # megamat's stage error (Tom, 2026-12-20)
SE_TIMES = 2.0
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
PANEL_KEYS: Tuple[Tuple[str, str, str], ...] = (('validation2', 'validation2', 'on'), (MIXTURES, 'cmix', 'on'),
                                                ('apl16', 'apl16', 'on'), ('apl16', 'apl16', 'off'))

# the read path's files: a part that writes a record refuses to start with uncommitted changes to any of them
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E207_lock.json', 'experiments/E135_antennal_lobe_dendrites.py', 'experiments/E135_lock.json',
    'experiments/E134_population_baseline.py', 'experiments/E134_lock.json',
    'experiments/E136_stage_population_fit.py', 'experiments/E139_normalization_ladder.py',
    'experiments/E142_imposed_calyx_runs.py', 'experiments/E200_diagnostic_odors_pn_stage.py',
    'experiments/E77_input_screen.py', 'experiments/E83_cross_wiring_fit.py', 'data_prep/stage_population_data.py',
    'kcq/harness.py', 'kcq/population_fit.py', 'kcq/stage_readings.py')

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'shared' in tests


# ---------------------------------------------------------------------------
# folders and records

def out_dir() -> Path:
    """<shared>/results/E207_antennal_lobe_sensitivity/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E207_antennal_lobe_sensitivity/<part>/ (created)."""
    d = (Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)) / part
    d.mkdir(parents=True, exist_ok=True)
    return d


def pieces_dir() -> Path:
    d = out_dir() / 'step1'
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads are written and read: outputs/<experiment>/reads/, then the archive's folder."""
    if 'local' in DIRS:
        return [local_dir('reads')]
    from kcq import stage_readings as R
    return R._archive_dirs(EXPERIMENT, 'reads')


def shared_file(rel: str) -> Path:
    return (Path(DIRS['shared']) if 'shared' in DIRS else H.shared_dir()) / rel


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _js(x):
    """`x` in json's types: numpy values and arrays as python's, tuples as lists, NaN as None."""
    if isinstance(x, Mapping):
        return {str(k): _js(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return _js(x.tolist())
    if isinstance(x, (list, tuple, set)):
        return [_js(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, Path):
        return str(x)
    return x


def _write_text(path: Path, text: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, path)
    return path


def _write_json(path: Path, obj) -> Path:
    return _write_text(path, json.dumps(_js(obj), indent=1) + '\n')


def _write_csv(path: Path, df: pd.DataFrame) -> Path:
    return _write_text(path, df.to_csv(index=False))


def _read_json(path: Path) -> Optional[dict]:
    p = Path(path)
    return json.loads(p.read_text()) if p.exists() else None


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _sha_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


# ---------------------------------------------------------------------------
# the port with the two forms

@dataclass
class SensTerms:
    """A rung's terms per shared glomerulus: E135's gains on the drive (1 where absent), the presynaptic sensitivities s
    (1 where absent) and the postsynaptic ones q (0 where absent)."""
    gains: Dict[str, float] = field(default_factory=dict)
    s: Dict[str, float] = field(default_factory=dict)
    q: Dict[str, float] = field(default_factory=dict)

    def vectors(self, glomeruli: Sequence[str]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(gains, s, q) over `glomeruli`; KeyError for a term on a glomerulus that is not one of them, ValueError for a
        value outside its bounds."""
        idx = {g: i for i, g in enumerate(glomeruli)}
        out = []
        for d, one, lim in ((self.gains, 1.0, None), (self.s, 1.0, S_BOUNDS), (self.q, 0.0, Q_BOUNDS)):
            v = np.full(len(idx), one)
            for g, x in d.items():
                if g not in idx:
                    raise KeyError(f'{g!r} is not one of the stage\'s glomeruli')
                if not np.isfinite(x) or (lim is not None and not lim[0] <= float(x) <= lim[1]):
                    raise ValueError(f'{g}: {x} is outside {lim}')
                v[idx[g]] = float(x)
            out.append(v)
        return out[0], out[1], out[2]

    def as_dict(self) -> dict:
        return {k: {g: float(v) for g, v in getattr(self, k).items()} for k in ('gains', 's', 'q')}

    @classmethod
    def from_dict(cls, d: Mapping) -> 'SensTerms':
        return cls(**{k: dict(d.get(k) or {}) for k in ('gains', 's', 'q')})

    def of(self, glomeruli: Iterable[str]) -> 'SensTerms':
        """The terms of `glomeruli` alone (a re-drawn wiring's stage may lack one)."""
        keep = set(glomeruli)
        return SensTerms(**{k: {g: v for g, v in getattr(self, k).items() if g in keep} for k in ('gains', 's', 'q')})

    def relabeled(self, names: Mapping[str, str]) -> 'SensTerms':
        """The terms with their glomerulus labels mapped (gains and sensitivities together)."""
        return SensTerms(**{k: {names[g]: v for g, v in getattr(self, k).items()} for k in ('gains', 's', 'q')})


def lateral_signal(inhA: np.ndarray, inhB: np.ndarray) -> np.ndarray:
    """L(t), the model's lateral signal (odors x steps): what olfsysm's PN layer adds to pn_inhadd."""
    return 0.25 * inhA + 0.75 * inhB


def pn_layer_sens(sp, spont: np.ndarray, orn: np.ndarray, inhA: np.ndarray, inhB: np.ndarray, home: np.ndarray,
                  gain: np.ndarray, s: np.ndarray, q: np.ndarray, reading: str = 'stage', full: bool = False
                  ) -> np.ndarray:
    """E135's `pn_layer` on virtual PNs with a sensitivity to the lateral signal per PN (the module docstring's
    equation): PN n is on glomerulus `home[n]`, its drive times `gain[n]`, with `s[n]` and `q[n]`. The spontaneous term
    stays the model's. The subtraction is in the PN equation's target, as E205's, at the previous step like every other
    term there. With s = 1 and q = 0 the arithmetic is `pn_layer`'s, in its order, so the result is the same to the
    bit.

    Args:
        sp: E135's StageParams.
        spont: the glomeruli's spontaneous ORN rates.
        orn: the ORN rates, odors x glomeruli x steps.
        inhA, inhB: the LN layer's traces, odors x steps.
        reading: E135's `windows` ('stage' or 'preset').
        full: the rates over time instead.

    Returns:
        The evoked rates (PNs x odors, Hz), or with `full` odors x PNs x steps.
    """
    if sp.noise_sd != 0 or sp.noise_mean != 0:
        raise ValueError('the port has no PN noise')
    home = np.asarray(home, dtype=int)
    gain, s, q = (np.asarray(x, dtype=float) for x in (gain, s, q))
    O, _, T = orn.shape
    N = len(home)
    spont_h = spont[home]
    spont_pn = spont_h * sp.pn_inhsc / (spont.sum() + sp.pn_inhadd)
    A, B = 0.25 * inhA, 0.75 * inhB
    L = lateral_signal(inhA, inhB)
    subtract = bool(np.any(q != 0))
    win, pre = AL.windows(sp, reading)
    pn = np.broadcast_to(spont_h[None, :], (O, N)).copy()
    acc_w, acc_p = pn * win[0], pn * pre[0]
    out = np.empty((O, N, T)) if full else None
    if full:
        out[:, :, 0] = pn
    inh = np.zeros((O, 1))
    for t in range(1, T):
        drive = (orn[:, :, t - 1] - spont[None, :])[:, home] * gain
        d = -pn + spont_pn[None, :] + 200.0 * np.tanh((drive + sp.pn_offset) * sp.pn_tanhsc / 200.0 * inh)
        if subtract:
            d = d - q * L[:, t - 1:t]
        inh = sp.pn_inhsc / (sp.pn_inhadd + s * A[:, t:t + 1] + s * B[:, t:t + 1])
        pn = pn + d * sp.dt / sp.pn_taum
        pn = np.where(0.0 < pn, pn, 0.0)
        if win[t]:
            acc_w += pn
        if pre[t]:
            acc_p += pn
        if full:
            out[:, :, t] = pn
    if full:
        return out
    return (acc_w / win.sum() - acc_p / pre.sum()).T


def run_virtual(stage, params: Optional[Mapping[str, float]], home: np.ndarray, gain: np.ndarray, s: np.ndarray,
                q: np.ndarray, reading: str = 'stage') -> np.ndarray:
    """`pn_layer_sens` on E135's `PNStage` at the global parameters `params` (its own where not given)."""
    sp = stage.sp.with_global(params)
    inhA, inhB = stage.ln(sp)
    return pn_layer_sens(sp, stage.spont, stage.orn(), inhA, inhB, home, gain, s, q, reading)


def run_sens(stage, params: Optional[Mapping[str, float]] = None, terms: Optional[SensTerms] = None,
             reading: str = 'stage') -> pd.DataFrame:
    """The PNs' odor-evoked rates (the stage's glomeruli x odors, Hz) with a rung's terms; the counterpart of E135's
    `PNStage.run`."""
    g, s, q = (SensTerms() if terms is None else terms).vectors(stage.glomeruli)
    x = run_virtual(stage, params, np.arange(len(stage.glomeruli)), g, s, q, reading)
    return pd.DataFrame(x, index=stage.glomeruli, columns=stage.odors)


def resting_rates(stage, params: Optional[Mapping[str, float]] = None, terms: Optional[SensTerms] = None
                  ) -> pd.Series:
    """Each PN's mean rate (Hz) over the baseline window before the odor, with a rung's terms: s scales the only divisor
    there is then too, so a small s raises it (and q lowers it)."""
    sp = stage.sp.with_global(params)
    inhA, inhB = stage.ln(sp)
    g, s, q = (SensTerms() if terms is None else terms).vectors(stage.glomeruli)
    x = pn_layer_sens(sp, stage.spont, stage.orn(), inhA, inhB, np.arange(len(stage.glomeruli)), g, s, q, full=True)
    pre = AL.windows(sp, 'stage')[1].astype(bool)
    return pd.Series(x[:, :, pre].mean(axis=(0, 2)), index=stage.glomeruli)


# ---------------------------------------------------------------------------
# the fits

def grid_value(p, which: str) -> np.ndarray:
    """A value at grid position p in [0, 1]: (9^p - 1) / 8 of the bound; s(1/2) = 1, q(0) = 0."""
    return (np.power(GRID_BASE, np.asarray(p, dtype=float)) - 1.0) / (GRID_BASE - 1.0) * BOUNDS[which][1]


def grid_position(v, which: str) -> np.ndarray:
    """`grid_value`'s inverse."""
    return np.log(np.asarray(v, dtype=float) / BOUNDS[which][1] * (GRID_BASE - 1.0) + 1.0) / np.log(GRID_BASE)


def sens_grid(stage, glomeruli: Sequence[str], params: Optional[Mapping[str, float]], gains: Mapping[str, float],
              which: str, n_grid: int = N_GRID) -> np.ndarray:
    """Each shared glomerulus's PN rates with its `which` value at every grid position, the gains held and the other
    form at the model's (one batched run; PNs are independent given the lateral signal): glomeruli x grid x odors."""
    idx = {g: i for i, g in enumerate(stage.glomeruli)}
    v = grid_value(np.linspace(0.0, 1.0, n_grid), which)
    home = np.repeat([idx[g] for g in glomeruli], n_grid)
    val = np.tile(v, len(glomeruli))
    gain = np.repeat([float(gains.get(g, 1.0)) for g in glomeruli], n_grid)
    s = val if which == 's' else np.ones(len(home))
    q = val if which == 'q' else np.zeros(len(home))
    return run_virtual(stage, params, home, gain, s, q).reshape(len(glomeruli), n_grid, -1)


def _interp(Y: np.ndarray, p: np.ndarray) -> np.ndarray:
    """The grid's rates (glomeruli x grid x odors) at one position per glomerulus, linear between knots."""
    n = Y.shape[1]
    pos = np.clip(np.asarray(p, dtype=float), 0.0, 1.0) * (n - 1)
    i0 = np.minimum(np.floor(pos).astype(int), n - 2)
    w = (pos - i0)[:, None]
    ar = np.arange(Y.shape[0])
    return Y[ar, i0] * (1 - w) + Y[ar, i0 + 1] * w


def terms_with(gains: Mapping[str, float], which: str, values: Mapping[str, float]) -> SensTerms:
    return SensTerms(gains=dict(gains), **{which: {g: float(v) for g, v in values.items()}})


def at_bounds(values: Mapping[str, float], which: str) -> Dict[str, str]:
    """The glomeruli whose value is at a bound: 'low' or 'high'."""
    out = {}
    for g, v in values.items():
        p = float(grid_position(v, which))
        if p <= AT_BOUND:
            out[g] = 'low'
        elif p >= 1.0 - AT_BOUND:
            out[g] = 'high'
    return out


def fit_values(stage, target, params: Optional[Mapping[str, float]], gains: Mapping[str, float], which: str,
               Y: Optional[np.ndarray] = None, maxiter: int = FIT_MAXITER) -> dict:
    """The values of `which` ('s' or 'q') of the target's glomeruli fitted to it, the gains held: E135's `fit_gains` with
    the value in the gain's place (E135's `matrix_loss`, L-BFGS-B on the grid position from the model's value, the rates
    interpolated from one batched run `Y`, `sens_grid`, and run exactly at the end).

    Returns:
        dict(values, terms, table (the exact rates, every glomerulus and odor), loss, loss_start (at the model's value),
        loss_interp, nit, at_bounds).
    """
    gl = target.glomeruli
    Y = sens_grid(stage, gl, params, gains, which) if Y is None else Y
    Yt = Y[:, :, [stage.odors.index(o) for o in target.odors]]
    p0 = np.full(len(gl), float(grid_position(MODEL_VALUE[which], which)))

    def f(p):
        return AL.matrix_loss_array(_interp(Yt, p), target)
    r = optimize.minimize(f, p0, method='L-BFGS-B', bounds=[(0.0, 1.0)] * len(gl),
                          options=dict(maxiter=maxiter, eps=FIT_EPS))
    v = np.clip(grid_value(np.clip(r.x, 0.0, 1.0), which), *BOUNDS[which])
    values = {g: float(x) for g, x in zip(gl, v)}
    terms = terms_with(gains, which, values)
    tab = run_sens(stage, params, terms)
    return dict(values=values, terms=terms, table=tab, loss=AL.matrix_loss(tab, target), loss_start=float(f(p0)),
                loss_interp=float(r.fun), nit=int(r.nit), at_bounds=at_bounds(values, which))


def published_weights(table: pd.DataFrame, glomeruli: Sequence[str]) -> Dict[str, float]:
    """The published values of the shared glomeruli over their mean; a shared glomerulus the table lacks takes 1, their
    mean."""
    v = table.set_index('glomerulus')['sensitivity'].astype(float)
    have = [g for g in glomeruli if g in v.index]
    m = float(v[have].mean())
    if not m > 0:
        raise ValueError('the published values of the shared glomeruli are all 0')
    return {g: float(v[g] / m) if g in v.index else 1.0 for g in glomeruli}


def fit_scale(stage, target, params: Optional[Mapping[str, float]], gains: Mapping[str, float],
              weights: Mapping[str, float], Y: Optional[np.ndarray] = None, n_scan: int = 161) -> dict:
    """Rung H's one scale c, s_g = c x weights[g], c from 0 to the value that puts the largest at s's bound: a scan and
    a bounded search around its best on the interpolated rates, run exactly at the end. The same record as `fit_values`,
    with 'published_scale'."""
    gl = target.glomeruli
    Y = sens_grid(stage, gl, params, gains, 's') if Y is None else Y
    Yt = Y[:, :, [stage.odors.index(o) for o in target.odors]]
    w = np.array([float(weights[g]) for g in gl])
    c_max = S_BOUNDS[1] / float(w.max())

    def f(c):
        return AL.matrix_loss_array(_interp(Yt, grid_position(np.clip(c * w, *S_BOUNDS), 's')), target)
    cs = np.linspace(0.0, c_max, n_scan)
    ls = np.array([f(c) for c in cs])
    k = int(np.argmin(ls))
    lo, hi = cs[max(k - 1, 0)], cs[min(k + 1, n_scan - 1)]
    r = optimize.minimize_scalar(f, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-4))
    c = float(r.x) if float(r.fun) < ls[k] else float(cs[k])
    values = {g: float(np.clip(c * x, *S_BOUNDS)) for g, x in zip(gl, w)}
    terms = terms_with(gains, 's', values)
    tab = run_sens(stage, params, terms)
    return dict(values=values, terms=terms, table=tab, loss=AL.matrix_loss(tab, target),
                loss_start=float(f(min(1.0, c_max))), loss_interp=float(min(r.fun, ls[k])), nit=int(r.nfev), published_scale=c,
                at_bounds=at_bounds(values, 's'))


# ---------------------------------------------------------------------------
# rung H's table

def published_path() -> Path:
    return shared_file(PUBLISHED_FILE)


def check_published(df: pd.DataFrame, glomeruli: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The table of published values, checked: PUBLISHED_COLUMNS there, one row per glomerulus, finite values not below
    0, every row with its source, and at least PUBLISHED_MIN_SHARED of the shared `glomeruli`. ValueError otherwise."""
    miss = [c for c in PUBLISHED_COLUMNS if c not in df.columns]
    if miss:
        raise ValueError(f'{PUBLISHED_FILE} lacks the columns {miss}')
    d = df.copy()
    d['glomerulus'] = d['glomerulus'].astype(str)
    v = pd.to_numeric(d['sensitivity'], errors='coerce')
    if d['glomerulus'].duplicated().any() or not np.isfinite(v).all() or (v < 0).any():
        raise ValueError(f'{PUBLISHED_FILE}: one row per glomerulus with a finite value that is not negative')
    if d['source'].isna().any() or (d['source'].astype(str).str.strip() == '').any():
        raise ValueError(f'{PUBLISHED_FILE}: every value names its source')
    d['sensitivity'] = v.astype(float)
    if glomeruli is not None and len(set(d['glomerulus']) & set(glomeruli)) < PUBLISHED_MIN_SHARED:
        raise ValueError(f'{PUBLISHED_FILE}: under {PUBLISHED_MIN_SHARED} of the shared glomeruli')
    return d


def published_values(glomeruli: Optional[Sequence[str]] = None) -> Optional[pd.DataFrame]:
    """The table of published values (`check_published`), or None while the lab has not supplied it: rung H is then
    off."""
    p = published_path()
    return check_published(pd.read_csv(p), glomeruli) if p.exists() else None


# ---------------------------------------------------------------------------
# the stage's inputs, kept as a record so that step 1 needs no olfsysm build

STAGE_FILE = 'stage_megamat.json'


def stage_record(stage) -> dict:
    """E135's `PNStage` as json (floats round-trip exactly): its glomeruli, odors, ORN deltas, spontaneous rates and
    layer parameters, with their sha256."""
    rec = dict(glomeruli=list(stage.glomeruli), odors=list(stage.odors),
               delta=[[float(x) for x in r] for r in stage.delta.to_numpy()], spont=[float(x) for x in stage.spont],
               sp=dataclasses.asdict(stage.sp))
    rec['sha256'] = _sha_text(json.dumps(_js(rec), sort_keys=True))
    return rec


def stage_from(rec: Mapping):
    """`stage_record`'s inverse; ValueError where the content is not its sha256's."""
    body = {k: v for k, v in rec.items() if k != 'sha256'}
    if _sha_text(json.dumps(_js(body), sort_keys=True)) != rec['sha256']:
        raise ValueError('the stage record is not the one its sha256 names')
    gl = list(rec['glomeruli'])
    return AL.PNStage(pd.DataFrame(rec['delta'], index=gl, columns=list(rec['odors']), dtype=float),
                      pd.Series(rec['spont'], index=gl, dtype=float), AL.StageParams(**rec['sp']))


def recorded_glomeruli() -> List[str]:
    """The family's glomeruli on the hemibrain's wiring in the model's order, as E135's step-2 provenance recorded them
    (the 'rung' arm sets every glomerulus)."""
    for p in sorted((H.results_dir(E135)).glob('provenance_2_*.json')):
        pt = (json.loads(p.read_text()).get('points') or {}).get('apl16_rung_real')
        if pt:
            return [str(g) for g in pt['info']['set_glomeruli']]
    raise FileNotFoundError("E135's provenance has no 'apl16_rung_real' point")


def hallem_tables() -> Tuple[pd.DataFrame, pd.Series, List[Path]]:
    """Hallem and Carlson's table in olfsysm's data: the rate changes (glomeruli x odors at 10^-2, columns by
    abbreviation), the spontaneous rates, and the files."""
    from pyolfsysm import util
    d = Path(util.data_root) / 'preprocessed_hallem'
    files = [d / 'hallem_orn_deltas.csv', d / 'hallem_sfr.csv']
    x = pd.read_csv(files[0], index_col=0).astype(float)
    if not all(str(c).endswith(' @ -2') for c in x.columns):
        raise RuntimeError("Hallem's columns are not all at 10^-2")
    x.columns = [H.odor_abbrev(c) for c in x.columns]
    x.index = x.index.astype(str)
    s = pd.read_csv(files[1], index_col=0).iloc[:, 0].astype(float)
    s.index = s.index.astype(str)
    return x, s, files


def stage_of_port(panel: str = PANEL):
    """The family's PN stage on a panel's input without an olfsysm build: the input of record on the model's glomeruli
    (`recorded_glomeruli`, 0 where the input has none), Hallem's spontaneous rates with their mean for the other
    glomeruli (fit_mb_model's rule) and olfsysm's default layer parameters."""
    require_no_mixtures(panel)
    gl = recorded_glomeruli()
    _, sfr, _ = hallem_tables()
    spont = pd.Series([float(sfr[g]) if g in sfr.index else float(sfr.mean()) for g in gl], index=gl)
    d = AL.panel_orn(panel).copy()
    d.columns = AL.odor_labels(d.columns)
    d.index = d.index.astype(str)
    return AL.PNStage(d.reindex(index=gl).fillna(0.0), spont, AL.StageParams())


def require_no_mixtures(panel: str, lock: Optional[Mapping] = None) -> None:
    """PermissionError for the mixture panel while the lock's 'mixtures_panel' setting is off."""
    if panel == MIXTURES and not mixtures_allowed(lock):
        raise PermissionError("the control / kiwi mixture input: the lock's 'mixtures_panel' setting is off")


def mixtures_allowed(lock: Optional[Mapping]) -> bool:
    """Whether the lock lets a part read the mixture panel: 'mixtures_panel' with 'allowed' true and 'authorized' naming
    who, when and the words. Never without a lock."""
    m = (lock or {}).get('mixtures_panel') or {}
    a = m.get('authorized') or {}
    return bool(m.get('allowed') is True and all(str(a.get(k) or '').strip() for k in ('who', 'when', 'words')))


# ---------------------------------------------------------------------------
# step 1's context: E135's flies, halves, folds and targets on the port's stage

def step1_context(stage, e135_lock: Optional[Mapping] = None, n_boot: int = AL.N_BOOT_KEEP):
    """E135's `Step1` on `stage`, with its populations, units, glomeruli, halves and folds (what E135's `step1_inputs`
    builds, without its olfsysm build)."""
    lk = AL.read_lock() if e135_lock is None else e135_lock
    units = lk.get('units', {})
    pop = AL.pn_population(units.get('fit_pn', lk.get('fit_units', AL.FIT_UNITS)))
    orn_t = AL.recorded_stage(AL.ORN_KEY, units.get('fit_orn', AL.FIT_ORN_UNITS))
    gl = [g for g in lk['glomeruli'] if g in stage.glomeruli]
    have = set().union(*[set(t.index) for t in orn_t.values()])
    pool = [g for g in H.apl16_orn_deltas().index if g in have and g in stage.glomeruli]
    return AL.Step1(stage, pop, AL.fly_stack(orn_t, gl, AL.MEGAMAT_ODORS), AL.fly_stack(orn_t, pool, AL.MEGAMAT_ODORS),
                    pool, lk, n_boot=n_boot, readings=READINGS, verbose=False)


class Cells:
    """Step 1's fits on one `Step1` context: each fold's measured gains (on the real labels, whatever the target's) and
    batched grids, kept by (normalization, flies, odors) so that the permuted fits share them.

    Args:
        ctx: E135's `Step1`.
        weights: rung H's published weights (`published_weights`), or None.
    """

    def __init__(self, ctx, weights: Optional[Mapping[str, float]] = None):
        self.ctx, self.stage, self.weights = ctx, ctx.stage, weights
        self._meas: Dict[tuple, dict] = {}
        self._gains: Dict[tuple, Dict[str, float]] = {}
        self._grids: Dict[tuple, np.ndarray] = {}
        for h, make in ctx.fit_t.items():
            for fold in ctx.folds:
                t = make(self.train_of(fold))
                self._meas[AL._key(t)] = self.measured(t)

    def train_of(self, fold: Sequence[str]) -> List[str]:
        return [o for f in self.ctx.folds for o in f if o not in set(fold)]

    def measured(self, t) -> dict:
        c = self.ctx
        return AL.measured_for(t, c.orn, c.orn_partners, c.partner_names, seed=c.seed)

    def gains(self, norm: str, t) -> Dict[str, float]:
        """E135's measured gains (R2m's rule: the measured gain over the stage's own, at this normalization) of a
        target's flies and odors."""
        k = (norm, *AL._key(t))
        if k not in self._gains:
            if AL._key(t) not in self._meas:
                self._meas[AL._key(t)] = self.measured(t)
            step = self._meas[AL._key(t)]['step']
            self._gains[k] = AL.measured_gain_start(step, AL.model_gains(self.stage, NORMS[norm], self.ctx.gl, t.odors))
        return self._gains[k]

    def grid(self, norm: str, which: str, t) -> np.ndarray:
        k = (norm, which, *AL._key(t))
        if k not in self._grids:
            if len(self._grids) >= 128:
                self._grids.clear()
            self._grids[k] = sens_grid(self.stage, self.ctx.gl, NORMS[norm], self.gains(norm, t), which)
        return self._grids[k]

    def fit(self, norm: str, rung: str, t) -> dict:
        """One fit of a rung on a target; G fits nothing."""
        g = self.gains(norm, t)
        if rung == 'G':
            tab = run_sens(self.stage, NORMS[norm], SensTerms(gains=g))
            return dict(values={}, terms=SensTerms(gains=g), table=tab, loss=AL.matrix_loss(tab, t), at_bounds={})
        Y = self.grid(norm, WHICH[rung], t)
        if rung == 'H':
            if self.weights is None:
                raise RuntimeError(f'rung H waits for {PUBLISHED_FILE}')
            return fit_scale(self.stage, t, NORMS[norm], g, self.weights, Y)
        return fit_values(self.stage, t, NORMS[norm], g, WHICH[rung], Y)

    def fit_one(self, norm: str, rung: str):
        """The fold fit E135's `cross_fit` takes."""
        def f(t, train):
            r = self.fit(norm, rung, t)
            return r['table'], fit_record(r)
        return f


def fit_record(r: Mapping) -> dict:
    """A fit's json record: its values, gains, losses, the values at a bound, rung H's scale ('published_scale')."""
    return dict(values=dict(r['values']), gains=dict(r['terms'].gains), loss=float(r['loss']),
                at_bounds=dict(r['at_bounds']), **{k: r[k] for k in ('loss_start', 'loss_interp', 'nit',
                                                                     'published_scale') if k in r})


def cross_record(out: Mapping, tables: bool = True) -> dict:
    """A cross-fit (E135's `cross_fit`) as json: per direction the folds' records, each reading's point, view errors and
    draws, and the held-out table; at the top each reading's mean over the directions, as E135's `keep_against` reads
    it."""
    rec = {}
    for d in AL._directions_of(out):
        o = out[d]
        rec[d] = dict(folds=o['folds'], by_reading={
            rd: dict(point=float(b['point']), draws=[float(x) for x in b['draws']],
                     views={k: float(v) for k, v in b['score'].views.items()})
            for rd, b in o['by_reading'].items()})
        if tables:
            t = o['table']
            rec[d]['table'] = dict(glomeruli=[str(g) for g in t.index], odors=list(t.columns),
                                   values=t.to_numpy(dtype=float).tolist())
    rec['by_reading'] = {rd: dict(point=float(b['point']), draws=[float(x) for x in b['draws']],
                                  directions={k: float(v) for k, v in b['directions'].items()})
                         for rd, b in out['by_reading'].items()}
    return rec


# ---------------------------------------------------------------------------
# step 0: the identities

def _max_diff(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not np.array_equal(np.isnan(a), np.isnan(b)):
        return float('inf')
    d = np.abs(a - b)
    return float(np.nanmax(d)) if np.isfinite(d).any() else 0.0


def port_identity(stage, gains: Mapping[str, float], params: Mapping[str, Mapping[str, float]]) -> List[dict]:
    """The port with s = 1 and q = 0 against E135's own `pn_layer`, at each of `params`, with no gain and with `gains`,
    in both readings and over time: the largest difference (Hz), which must be 0."""
    rows = []
    one = dict.fromkeys(gains, 1.0)
    zero = dict.fromkeys(gains, 0.0)
    for name, p in params.items():
        for what, g in (('model', {}), ('measured gains', dict(gains))):
            terms = AL.Terms(gains=g) if g else None
            mine = SensTerms(gains=g, s=one, q=zero)
            for rd in ('stage', 'preset'):
                d = _max_diff(run_sens(stage, p, mine, rd), stage.run(p, terms, reading=rd))
                rows.append(dict(params=name, terms=what, reading=rd, max_abs_diff_hz=d, ok=d == 0.0))
            sp = stage.sp.with_global(p)
            inhA, inhB = stage.ln(sp)
            home = np.arange(len(stage.glomeruli))
            gv, sv, qv = mine.vectors(stage.glomeruli)
            a = pn_layer_sens(sp, stage.spont, stage.orn(), inhA, inhB, home, gv, sv, qv, full=True)
            b = AL.pn_layer(sp, stage.spont, stage.orn(), inhA, inhB, None if terms is None else
                            terms.matrix(stage.glomeruli), None if terms is None else home, full=True)
            d = _max_diff(a, b)
            rows.append(dict(params=name, terms=what, reading='over time', max_abs_diff_hz=d, ok=d == 0.0))
    return rows


def e135_identity(ctx) -> dict:
    """E135's saved held-out tables of its model rung (R0, the family's normalization) and its measured gains (R2m, each
    fold's at that fold's saved global parameters), made again through `run_sens` with s = 1 and q = 0 written out,
    against step1_tables.csv, and their held-out errors against step1_rungs.csv."""
    d = H.results_dir(E135)
    files = {n: d / n for n in ('step1_tables.csv', 'step1_fits.json', 'step1_rungs.csv')}
    T = pd.read_csv(files['step1_tables.csv'], float_precision='round_trip')
    fits = json.loads(files['step1_fits.json'].read_text())['folds']
    rungs = pd.read_csv(files['step1_rungs.csv'], float_precision='round_trip').set_index('rung')
    stage, rows = ctx.stage, []
    one, zero = dict.fromkeys(ctx.gl, 1.0), dict.fromkeys(ctx.gl, 0.0)
    for rung in ('R0', 'R2m'):
        def f(t, train, rung=rung):
            dr = next(f'{a}->{b}' for a, b in ctx.directions if set(t.flies.flies) == set(ctx.halves[a]))
            k = next(i for i, fo in enumerate(ctx.folds) if not set(fo) & set(train))
            r = fits[rung][dr][k]
            if list(r['held_out']) != list(ctx.folds[k]):
                raise RuntimeError(f"E135's fold {k} is not this lock's")
            p = None if rung == 'R0' else fits['R1'][dr][k]['params']
            g = {} if rung == 'R0' else r['gains']
            return run_sens(stage, p, SensTerms(gains=dict(g), s=one, q=zero)), {}
        out = ctx.cf(f)
        for dr in AL._directions_of(out):
            s = T[(T.rung == rung) & (T.direction == dr)].pivot(index='glomerulus', columns='odor', values='value')
            t = out[dr]['table']
            diff = _max_diff(t, s.reindex(index=t.index, columns=t.columns))
            pt, rec = out[dr]['point'], float(rungs.loc[rung, f'point_{dr}'])
            rows.append(dict(rung=rung, direction=dr, max_abs_diff_table=diff, point=pt, point_of_record=rec,
                             point_diff=abs(pt - rec), ok=bool(diff <= IDENTITY_TOL_HZ and
                                                               abs(pt - rec) <= IDENTITY_TOL_POINT)))
        rec = float(rungs.loc[rung, 'point'])
        rows.append(dict(rung=rung, direction='mean', max_abs_diff_table=None, point=out['point'], point_of_record=rec,
                         point_diff=abs(out['point'] - rec), ok=bool(abs(out['point'] - rec) <= IDENTITY_TOL_POINT)))
    return dict(rows=rows, ok=all(r['ok'] for r in rows), sha256={n: _sha256(p) for n, p in files.items()})


def fitted_identity(stage) -> dict:
    """The fitted model's normalization: its values are those of E136's verdict (E142's `a1_point`); the port there
    returns the PN rates of the fitted model's own saved megamat run on the hemibrain's wiring (E136's, by E142's
    `a1_saved`; E134's reading); and megamat's strength error at both normalizations, by E200's reader, is the
    record's."""
    from experiments import E136_stage_population_fit as E136
    from experiments import E142_imposed_calyx_runs as E142
    from experiments import E200_diagnostic_odors_pn_stage as E200
    pt = E142.a1_point()
    rec = dict(values=dict(got=pt['pn_kws'], lock=NORMS['fitted'], ok=pt['pn_kws'] == NORMS['fitted']),
               source=pt['source'], source_sha256=pt['sha256'])
    run = E142.a1_saved(PANEL, 'real', pt)
    if run is None:
        rec['saved_run'] = dict(ok=False, why="the fitted model's saved megamat run on 'real' is not on hand")
    else:
        got = AL.e134_pn_rates(run.conditions['on'])
        got.columns = [H.odor_abbrev(c) for c in got.columns]
        mine = run_sens(stage, NORMS['fitted'], SensTerms(s=dict.fromkeys(stage.glomeruli, 1.0),
                                                          q=dict.fromkeys(stage.glomeruli, 0.0)))
        same = set(got.index) == set(mine.index) and set(got.columns) == set(mine.columns)
        d = _max_diff(got.reindex(index=mine.index, columns=mine.columns), mine) if same else float('inf')
        rec['saved_run'] = dict(tag=run.tag, max_abs_diff_hz=d, tol_hz=IDENTITY_TOL_RUN_HZ,
                                ok=bool(d <= IDENTITY_TOL_RUN_HZ))
    fl = E136.Flies('held', stages=('pn_dendrite',), views=None)
    meg = E200.megamat_stimuli()
    pop, ref = fl.cache.get(('pn_dendrite', PANEL, 'on')), fl.reference('pn_dendrite', meg)
    err = {}
    for norm, key in (('family', 'family_half_second'), ('fitted', 'fitted_half_second')):
        U = run_sens(stage, NORMS[norm])[meg]
        err[norm] = dict(strength=float(np.mean([E200.read_table(U, pop, ref, list(ref.odors), s).views['strength']
                                                 for s in E200.t_seeds()])),
                         of_record=float(E200.IDENTITY_RECORD[key]['value']))
        err[norm]['ok'] = bool(abs(err[norm]['strength'] - err[norm]['of_record']) <= IDENTITY_TOL_RECORD)
    rec['errors_of_record'] = err
    rec['ok'] = bool(rec['values']['ok'] and rec['saved_run']['ok'] and all(v['ok'] for v in err.values()))
    return rec


def identities(ctx) -> dict:
    """Step 0's identities: `port_identity` at both normalizations and at every fold's saved R1 parameters,
    `e135_identity` and `fitted_identity`. 'ok' false is outcome (z)."""
    r1 = json.loads((H.results_dir(E135) / 'step1_fits.json').read_text())['folds']['R1']
    t = AL.Target.make(ctx.pop, list(ctx.odors), ctx.gl)
    m = AL.measured_for(t, ctx.orn, ctx.orn_partners, ctx.partner_names, seed=ctx.seed)
    gains = AL.measured_gain_start(m['step'], AL.model_gains(ctx.stage, None, ctx.gl, ctx.odors))
    params = dict(NORMS, **{f'E135 R1 {d} fold {k}': f['params'] for d, fs in r1.items() for k, f in enumerate(fs)})
    port = port_identity(ctx.stage, gains, params)
    rec = dict(port=dict(n=len(port), max_abs_diff_hz=max(r['max_abs_diff_hz'] for r in port),
                         failed=[r for r in port if not r['ok']], ok=all(r['ok'] for r in port)),
               e135=e135_identity(ctx), fitted=fitted_identity(ctx.stage))
    rec['ok'] = bool(rec['port']['ok'] and rec['e135']['ok'] and rec['fitted']['ok'])
    return rec


# ---------------------------------------------------------------------------
# step 0: the terminals against Hallem's rates, from recordings alone

def _slopes_on_sum(y: np.ndarray, x: np.ndarray, z: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Per glomerulus (rows), y = a x + c x z by least squares over its finite odors, z standardized per row: (a, c)."""
    a, c = np.full(len(y), np.nan), np.full(len(y), np.nan)
    for i in range(len(y)):
        ok = np.isfinite(y[i]) & np.isfinite(x[i]) & np.isfinite(z[i])
        if ok.sum() < 3:
            continue
        coef, _, rank, _ = np.linalg.lstsq(np.column_stack([x[i, ok], x[i, ok] * z[i, ok]]), y[i, ok], rcond=None)
        if rank == 2:
            a[i], c[i] = coef
    return a, c


def _standard(z: np.ndarray) -> np.ndarray:
    return (z - np.nanmean(z, axis=1, keepdims=True)) / np.nanstd(z, axis=1, keepdims=True)


def _common_fit(Y: np.ndarray, X: np.ndarray, Z: np.ndarray, n_iter: int = 200, tol: float = 1e-12
                ) -> Tuple[np.ndarray, float, np.ndarray]:
    """y_g = a_g x_g (1 + b z_g) with one b for every glomerulus, each row in units of its own SD: alternating least
    squares over (a_g, b). Returns (a, b, the fitted values)."""
    ok = np.isfinite(Y) & np.isfinite(X) & np.isfinite(Z)
    y, x, z = (np.where(ok, v, 0.0) for v in (Y, X, Z))
    b = 0.0
    a = np.zeros(len(y))
    for _ in range(n_iter):
        m = x * (1.0 + b * z)
        a = (y * m).sum(1) / np.maximum((m * m).sum(1), 1e-300)
        u = a[:, None] * x * z
        b_new = float(((y - a[:, None] * x) * u).sum() / max((u * u).sum(), 1e-300))
        if abs(b_new - b) < tol:
            b = b_new
            break
        b = b_new
    return a, b, np.where(ok, a[:, None] * x * (1.0 + b * z), np.nan)


def hallem_statistic(Y: np.ndarray, X: np.ndarray, Z: np.ndarray) -> Tuple[float, float, np.ndarray]:
    """(the squared error that a slope per glomerulus removes beyond one common slope, over the error left; the common
    slope; the common fit's values)."""
    _, b, F = _common_fit(Y, X, Z)
    a, c = _slopes_on_sum(Y, X, Z)
    own = a[:, None] * X + c[:, None] * X * Z
    e0, e1 = float(np.nansum((Y - F) ** 2)), float(np.nansum((Y - own) ** 2))
    return (e0 - e1) / e1 if e1 > 0 else np.inf, b, F


def terminals_against_hallem(orn: np.ndarray, glomeruli: Sequence[str], odors: Sequence[str], hallem: pd.DataFrame,
                             n_perm: int = N_HALLEM_PERM, n_boot: int = N_HALLEM_BOOT, seed: int = SEED,
                             summed: str = 'terminals, without its own') -> dict:
    """Step 0's read, from recordings alone: each glomerulus's terminal response (fly mean) against Hallem's rate for
    its receptor, along the odor's summed input. Per glomerulus y = a x (1 + beta z): x Hallem's rate change (spikes/s,
    at 10^-2), z the odor's summed terminal response (SDs over the odors), beta the change of the response per spike/s
    with one SD more of summed input. A beta that differs between glomeruli says that the terminals already show a
    sensitivity.

    Args:
        orn: the terminals' responses, flies x glomeruli x odors.
        hallem: Hallem's rate changes, glomeruli x odors (`hallem_tables`).
        summed: which sum z is: 'terminals, without its own' (of record), 'terminals' (E135's `_total`) or 'Hallem' (the
            sum of Hallem's own rates).

    Returns:
        dict(rows per glomerulus: a, beta with its 90 % interval over resampled flies, n_odors; common_beta, its p by
        permuting the odors' sums; heterogeneity: the statistic and its p by permuting the common fit's residuals over
        the odors; halves_rho: the median Spearman ρ of the betas between random halves of the flies; differs).
    """
    od = [o for o in odors if o in hallem.columns]
    gl = [g for g in glomeruli if g in hallem.index]
    if len(od) < HALLEM_MIN_ODORS or len(gl) < 3:
        raise ValueError(f"{len(od)} odors and {len(gl)} glomeruli shared with Hallem's table")
    gi, oi = [list(glomeruli).index(g) for g in gl], [list(odors).index(o) for o in od]
    X = hallem.loc[gl, od].to_numpy(dtype=float)

    def parts(stack):
        m = AL._nanmean(stack)
        y = m[np.ix_(gi, oi)]
        if summed == 'Hallem':
            tot = np.broadcast_to(np.nansum(hallem[od].to_numpy(dtype=float), axis=0), y.shape)
        else:
            tot = np.broadcast_to(np.nansum(m[:, oi], axis=0), y.shape)
            if summed == 'terminals, without its own':
                tot = tot - np.where(np.isfinite(y), y, 0.0)
            elif summed != 'terminals':
                raise ValueError(f'{summed=}')
        sd = np.nanstd(y, axis=1, keepdims=True)
        return y / np.where(sd > 0, sd, np.nan), _standard(np.array(tot, dtype=float)), sd[:, 0]

    Y, Z, sd = parts(orn)
    a, c = _slopes_on_sum(Y, X, Z)
    beta = c / a
    stat, b, F = hallem_statistic(Y, X, Z)
    rng = np.random.default_rng([int(seed), HALLEM_TAG])
    res = Y - F
    exceed_h = exceed_b = 0
    for _ in range(int(n_perm)):
        k = rng.permutation(len(od))
        exceed_h += hallem_statistic(F + res[:, k], X, Z)[0] >= stat
        exceed_b += abs(_common_fit(Y, X, Z[:, k])[1]) >= abs(b)
    B = np.full((int(n_boot), len(gl)), np.nan)
    n = orn.shape[0]
    for i in range(int(n_boot)):
        y, z, _ = parts(orn[rng.integers(0, n, n)])
        ai, ci = _slopes_on_sum(y, X, z)
        B[i] = ci / ai
    lo, hi = np.nanquantile(B, [0.05, 0.95], axis=0)
    rhos = []
    for _ in range(100):
        k = rng.permutation(n)
        bs = []
        for h in (k[:n // 2], k[n // 2:]):
            y, z, _ = parts(orn[h])
            ai, ci = _slopes_on_sum(y, X, z)
            bs.append(ci / ai)
        ok = np.isfinite(bs[0]) & np.isfinite(bs[1])
        if ok.sum() > 3:
            rhos.append(float(stats.spearmanr(bs[0][ok], bs[1][ok]).correlation))
    p_h, p_b = (1 + exceed_h) / (1 + n_perm), (1 + exceed_b) / (1 + n_perm)
    rows = [dict(glomerulus=g, a_per_spike_s=float(a[i] * sd[i]), beta=float(beta[i]), beta_lo=float(lo[i]),
                 beta_hi=float(hi[i]), n_odors=int(np.isfinite(Y[i]).sum())) for i, g in enumerate(gl)]
    return dict(summed=summed, odors=od, glomeruli=gl, n_flies=int(n), rows=rows, common_beta=float(b), common_p=p_b,
                heterogeneity=float(stat), heterogeneity_p=p_h,
                halves_rho=float(np.median(rhos)) if rhos else None, alpha=HALLEM_ALPHA,
                differs=bool(p_h <= HALLEM_ALPHA),
                concentrations="Hallem's rates are at 10^-2 and the terminals' recordings at 10^-3: within the rule's "
                               "one log10 unit, but not the same concentration")


# ---------------------------------------------------------------------------
# step 1: the pieces

@dataclass(frozen=True)
class Piece:
    """One unit of step 1's work: a rung at a normalization, 'cross' (the cross-fit), 'all' (the fits to all seven
    flies), 'perm' (the permuted-label fits of `index`) or 'deal' (the deals)."""
    norm: str
    rung: str
    kind: str
    index: Tuple[int, ...] = ()

    @property
    def name(self) -> str:
        s = f'{self.norm}_{self.rung}_{self.kind}'
        return f'{s}{self.index[0]:02d}-{self.index[-1]:02d}' if self.index else s


def planned_pieces(with_h: bool = False) -> List[Piece]:
    """Step 1's pieces in the order a lane takes them: every cross-fit, the fits to all flies, then the controls."""
    rungs = [r for r in RUNGS if r != 'H' or with_h]
    out = [Piece(n, r, k) for k in ('cross', 'all') for n in NORM_NAMES for r in rungs]
    chunks = [tuple(range(i, min(i + PERM_CHUNK, N_PERM))) for i in range(0, N_PERM, PERM_CHUNK)]
    for n in NORM_NAMES:
        for r in rungs:
            if r != 'G':
                out += [Piece(n, r, 'perm', c) for c in chunks] + [Piece(n, r, 'deal')]
    return out


def piece_path(piece: Piece) -> Path:
    return pieces_dir() / f'{piece.name}.json'


def permutation_seed(i: int, seed: int = SEED) -> int:
    """The seed of permuted-label fit `i` (the same labels for every rung and normalization)."""
    return int(np.random.default_rng([int(seed), PERM_TAG, int(i)]).integers(1 << 30))


def deal_of(i: int, glomeruli: Sequence[str], seed: int = SEED) -> Dict[str, str]:
    """Deal `i`: each glomerulus and the one whose fitted value it is dealt (the same deal in every fold, direction,
    rung and normalization)."""
    g = list(glomeruli)
    k = np.random.default_rng([int(seed), DEAL_TAG, int(i)]).permutation(len(g))
    return {a: g[j] for a, j in zip(g, k)}


def dealt(values: Mapping[str, float], deal: Mapping[str, str]) -> Dict[str, float]:
    return {g: float(values[h]) for g, h in deal.items()}


def run_cross(cells: Cells, norm: str, rung: str) -> dict:
    return cross_record(cells.ctx.cf(cells.fit_one(norm, rung)))


def run_permuted(cells: Cells, norm: str, rung: str, index: Sequence[int]) -> List[dict]:
    """The rung fitted to dendrites whose odor labels are permuted among each fold's training odors (E135's
    `permuted_targets`), the gains the real fits', read on the real held-out flies and odors: per permutation each
    reading's held-out error."""
    c, rows = cells.ctx, []
    for i in index:
        out = AL.cross_fit(cells.fit_one(norm, rung), c.folds, c.permuted_targets(permutation_seed(i)), c.read_t,
                           c.directions, 1, c.seed, readings=c.readings)
        rows.append(dict(index=int(i), seed=permutation_seed(i), **control_points(out)))
    return rows


def control_points(out: Mapping) -> dict:
    return dict(points={rd: float(b['point']) for rd, b in out['by_reading'].items()},
                directions={rd: {k: float(v) for k, v in b['directions'].items()}
                            for rd, b in out['by_reading'].items()})


def run_deals(cells: Cells, norm: str, rung: str, cross: Mapping, n: int = N_DEAL) -> List[dict]:
    """The cross-fit's own fitted values dealt to other glomeruli (`deal_of`), nothing refitted, the gains left in
    place, read on the held-out flies and odors: per deal each reading's held-out error."""
    c, stage, gl, which = cells.ctx, cells.stage, cells.ctx.gl, WHICH[rung]
    deals = [deal_of(i, gl) for i in range(int(n))]
    idx = {g: i for i, g in enumerate(stage.glomeruli)}
    home = np.tile([idx[g] for g in gl], len(deals))
    cache: Dict[tuple, np.ndarray] = {}
    halves = {tuple(c.fit_t[a](cells.train_of(c.folds[0])).flies.flies): f'{a}->{b}' for a, b in c.directions}

    def tables(t, train) -> np.ndarray:
        k = AL._key(t)
        if k not in cache:
            fold = next(i for i, f in enumerate(c.folds) if not set(f) & set(train))
            r = cross[halves[tuple(t.flies.flies)]]['folds'][fold]
            v = np.concatenate([[dealt(r['values'], d)[g] for g in gl] for d in deals])
            g = np.tile([float(r['gains'].get(x, 1.0)) for x in gl], len(deals))
            one, zero = np.ones(len(v)), np.zeros(len(v))
            cache[k] = run_virtual(stage, NORMS[norm], home, g, v if which == 's' else one, v if which == 'q' else zero
                                   ).reshape(len(deals), len(gl), -1)
        return cache[k]

    rows = []
    for i in range(len(deals)):
        out = AL.cross_fit(lambda t, train: (pd.DataFrame(tables(t, train)[i], index=gl, columns=stage.odors), {}),
                           c.folds, c.fit_t, c.read_t, c.directions, 1, c.seed, readings=c.readings)
        rows.append(dict(index=i, deal=deals[i], **control_points(out)))
    return rows


def run_all_flies(cells: Cells, norm: str, rung: str) -> Dict[str, dict]:
    """The rung fitted to all seven PN flies for step 2 (E135's ruling 5, `rung_fits_all_flies`): fold by fold and once
    on all 17 odors, each fit with the one factor that holds its table at the rate scale of the fitted model's own stage
    (the pooled SD over the shared glomeruli and the fit's odors)."""
    c = cells.ctx
    base = run_sens(cells.stage, NORMS['fitted'], reading=AL.SCALE_READING)
    out = {}
    for k, train in [(str(i), cells.train_of(f)) for i, f in enumerate(c.folds)] + [('all', list(c.odors))]:
        t = AL.Target.make(c.pop, train, c.gl)
        r = cells.fit(norm, rung, t)
        x = run_sens(cells.stage, NORMS[norm], r['terms'], AL.SCALE_READING)
        rest = resting_rates(cells.stage, NORMS[norm], r['terms'])[c.gl]
        out[k] = dict(held_out=[o for o in c.odors if o not in set(train)], train=list(train),
                      resting_hz={g: float(x) for g, x in rest.items()},
                      terms=r['terms'].as_dict(), scale=scale_factor(base, x, c.gl, train), **fit_record(r))
    return out


def scale_factor(base: pd.DataFrame, table: pd.DataFrame, glomeruli: Sequence[str], odors: Sequence[str]) -> float:
    """The pooled SD of the base's evoked rates over the table's."""
    b, x = (t.loc[list(glomeruli), list(odors)].to_numpy(dtype=float) for t in (base, table))
    if not np.nanstd(x) > 0:
        raise ValueError("the rung's rates do not vary")
    return float(np.nanstd(b) / np.nanstd(x))


def run_piece(cells: Cells, piece: Piece) -> dict:
    n, r = piece.norm, piece.rung
    if piece.kind == 'cross':
        return dict(cross=run_cross(cells, n, r))
    if piece.kind == 'all':
        return dict(fits=run_all_flies(cells, n, r))
    if piece.kind == 'perm':
        return dict(controls=run_permuted(cells, n, r, piece.index))
    cross = _read_json(piece_path(Piece(n, r, 'cross')))
    if cross is None:
        raise FileNotFoundError(f'{piece.name} deals the values of {Piece(n, r, "cross").name}, which is not done')
    return dict(controls=run_deals(cells, n, r, cross['cross']))


# ---------------------------------------------------------------------------
# step 1: "kept"

def exceeded(gain: float, control_gains: Sequence[float]) -> int:
    """How many controls a gain is above."""
    return int(sum(float(gain) > float(x) for x in control_gains))


def kept_rule(rung: Mapping, base: Mapping, permuted: Sequence[Mapping], deals: Sequence[Mapping],
              reading: str = AL.KEEP_READING, need: int = MIN_EXCEEDED) -> dict:
    """"Kept" of a rung against G in one reading (pure on `cross_record`s and the controls' rows).

    Of record E135's rule (`keep_against`): the held-out matrix error, the mean of the two directions, is lower than G's
    by more than two standard errors of the paired difference over resampled flies and no higher in either direction;
    and the rung's gain over G is above that of at least `need` of the permuted-label fits and of the deals. Beside, the
    entry's words taken literally ('kept_each_direction'): more than two standard errors in each direction on its own.
    """
    k = AL.keep_against(rung, base, reading)
    a, b = rung['by_reading'][reading], base['by_reading'][reading]
    each = {}
    for d in AL._directions_of(rung):
        x, y = rung[d]['by_reading'][reading], base[d]['by_reading'][reading]
        se = float(np.nanstd(np.asarray(y['draws']) - np.asarray(x['draws']), ddof=1))
        diff = float(y['point'] - x['point'])
        each[d] = dict(diff=diff, se=se, beyond=bool(diff > AL.KEEP_SE_MULT * se))
    gain = float(b['point'] - a['point'])
    n_p = exceeded(gain, [b['point'] - r['points'][reading] for r in permuted])
    n_d = exceeded(gain, [b['point'] - r['points'][reading] for r in deals])
    full = len(permuted) == N_PERM and len(deals) == N_DEAL
    controls = bool(n_p >= need and n_d >= need) if full else None
    both = all(v['beyond'] for v in each.values())
    return dict(reading=reading, error=float(a['point']), error_G=float(b['point']), gain=gain, se=float(k['se']),
                no_higher_each_direction=bool(k['no_higher_each_direction']), directions=each,
                flies_and_odors=bool(k['kept']), n_permuted=len(permuted), above_permuted=n_p, n_deals=len(deals),
                above_deals=n_d, need=int(need), beyond_controls=controls,
                kept=None if controls is None else bool(k['kept'] and controls),
                kept_each_direction=None if controls is None else bool(both and controls))


def step2_choice(cells: Mapping[Tuple[str, str], Mapping]) -> Optional[dict]:
    """The kept rung step 2 reads (pure; `cells`: {(normalization, rung): `kept_rule`} in the reading of record): among
    the kept, one at the fitted model's normalization before one at the family's, then the lowest held-out matrix error.
    None where none is kept."""
    kept = [(n != 'fitted', float(v['error']), n, r) for (n, r), v in cells.items() if v.get('kept')]
    if not kept:
        return None
    _, e, n, r = min(kept)
    return dict(norm=n, rung=r, error=e, others=sorted(f'{b}_{c}' for _, _, b, c in kept if (b, c) != (n, r)),
                crosses_normalizations=n != 'fitted')


# ---------------------------------------------------------------------------
# step 1: the order test on the named extremes

def order_test(values: Mapping[str, float], n: int = N_ORDER, seed: int = SEED, order=ORDER,
               alpha: float = ORDER_ALPHA) -> dict:
    """Whether fitted sensitivities follow the named extremes (pure). Each extreme that the fitted glomeruli hold is
    scored on the values' ranks (0 lowest to 1 highest): the rank for 'high', 1 less it for 'low' and 'none', half of 1
    plus the difference of ranks for 'above' (VM7 the mean of VM7d and VM7v). The statistic is the scores' mean, its p
    the share of `n` random deals of the values at least as high. 'found' where every testable extreme lies on its side
    and p <= `alpha`; None where none is testable."""
    g = [k for k, v in values.items() if np.isfinite(v)]
    r = (stats.rankdata([values[k] for k in g]) - 1.0) / max(len(g) - 1, 1)
    pos = {k: i for i, k in enumerate(g)}
    tests, rows = [], []
    for name, kind, hi, lo, source in order:
        a, b = [pos[x] for x in hi if x in pos], [pos[x] for x in lo if x in pos]
        ok = bool(a) and (kind != 'above' or bool(b))
        rows.append(dict(name=name, kind=kind, source=source, testable=ok,
                         values={x: float(values[x]) for x in (*hi, *lo) if x in pos}))
        if ok:
            tests.append((kind, a, b))

    def scores(q):
        out = []
        for kind, a, b in tests:
            m = float(np.mean(q[a]))
            out.append(m if kind == 'high' else 1.0 - m if kind == 'low' else 0.5 + 0.5 * (m - float(np.mean(q[b]))))
        return np.array(out)
    if not tests:
        return dict(rows=rows, n_testable=0, found=None, statistic=None, p=None)
    s = scores(r)
    for row, x in zip([x for x in rows if x['testable']], s):
        row.update(score=float(x), on_its_side=bool(x > 0.5))
    rng = np.random.default_rng([int(seed), ORDER_TAG])
    T = float(s.mean())
    p = (1 + sum(scores(r[rng.permutation(len(r))]).mean() >= T - 1e-12 for _ in range(int(n)))) / (1 + int(n))
    return dict(rows=rows, n_testable=len(tests), statistic=T, p=float(p), alpha=alpha,
                found=bool((s > 0.5).all() and p <= alpha))


def published_order(values: Mapping[str, float], published: Mapping[str, float], n: int = N_ORDER, seed: int = SEED
                    ) -> dict:
    """Once the lab's table is there: the Spearman ρ of the fitted sensitivities with the published ones over the
    glomeruli both have, and the share of `n` random deals of the fitted values with a ρ at least as high (its p)."""
    g = [k for k in values if k in published]
    a, b = (stats.rankdata([d[k] for k in g]) for d in (values, published))
    a, b = a - a.mean(), b - b.mean()
    d = float(np.sqrt((a * a).sum() * (b * b).sum()))
    if len(g) < 3 or d == 0:
        return dict(n_glomeruli=len(g), rho=None, p=None)
    rng = np.random.default_rng([int(seed), ORDER_TAG, 1])
    rho = float((a * b).sum() / d)
    p = (1 + sum(float((rng.permutation(a) * b).sum() / d) >= rho - 1e-12 for _ in range(int(n)))) / (1 + int(n))
    return dict(n_glomeruli=len(g), rho=rho, p=float(p))


# ---------------------------------------------------------------------------
# beside: the diagnostic odors

DIAG_READINGS: Tuple[str, ...] = ('i', 'ii', 'i_28', 'ii_28')


def diagnostic_errors(stage, fits: Mapping[Tuple[str, str], Mapping]) -> List[dict]:
    """Every rung (its fit to all seven flies and all 17 odors) read on the 24 diagnostic odors, to which nothing is
    fitted, by E200's readings (i: the diagnostics alone in their own unit; ii: with megamat's in megamat's unit; '_28'
    on the shared 28), strength and matrix errors against both halves of the flies; with the bare stage ('model') at
    both normalizations beside E200's own values."""
    from experiments import E200_diagnostic_odors_pn_stage as E200
    lock = E200.require_lock(final=True)
    E200.require_identity(lock)
    diag = E200.diag_stimuli(lock)
    st = AL.stage_on_input(stage, E200.combined_input(diag))
    spec = {k: v for k, v in E200.step1_readings(diag).items() if k in DIAG_READINGS}
    pops, _ = E200.step1_populations(spec, diag)
    halves = lock['inventory']['summary']['halves']['pn_dendrite']
    sides = {rd: E200.Sides(pops[rd], halves, s['odors'], E200.reading_of(s['glomeruli'])) for rd, s in spec.items()}
    tables = {(n, 'model'): run_sens(st, NORMS[n]) for n in NORM_NAMES}
    tables.update({k: run_sens(st, NORMS[k[0]], SensTerms.from_dict(f['all']['terms'])) for k, f in fits.items()})
    old = pd.read_csv(E200.out_dir() / 'step1_errors.csv', float_precision='round_trip')
    names = {'family': E200.FAMILY_SETTING, 'fitted': E200.FITTED_SETTING}
    rows = []
    for (n, r), U in tables.items():
        for rd, sd in sides.items():
            for h, v in E200.table_errors(U, sd, E200.t_seeds()).items():
                row = dict(norm=n, rung=r, reading=rd, half=h, strength=v['strength'], matrix=v['matrix'])
                if r == 'model':
                    x = old[(old.pulse == E200.HALF_SECOND) & (old.reading == rd) & (old['kind'] == 'setting') &
                            (old.table == names[n]) & (old.half == h)]
                    row['strength_of_E200'] = float(x.strength.iloc[0]) if len(x) == 1 else np.nan
                rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# steps 2 and 3: the read list, by the gates

ROW_KEYS: Tuple[str, ...] = ('step', 'tag', 'arm', 'panel', 'wiring')


def tag_of(arm: str, panel: str, wiring: str) -> str:
    """'<panel>_<arm>_<wiring>', e.g. 'megamat_fitted-S_perm_real'."""
    return f'{panel}_{arm}_{wiring}'


def arm_name(choice: Mapping) -> str:
    return f"{choice['norm']}-{choice['rung']}"


def _row(step: int, arm: str, panel: str, wiring: str) -> dict:
    return dict(step=step, tag=tag_of(arm, panel, wiring), arm=arm, panel=panel, wiring=wiring)


def step2_rows(choice: Optional[Mapping]) -> List[dict]:
    """Step 2's reads (pure): none without a kept rung; else megamat on STEP2_WIRINGS with the base, the rung's table and
    the table of the rung with its glomerulus labels permuted: 6."""
    if not choice:
        return []
    a = arm_name(choice)
    rows = [_row(2, arm, PANEL, w) for w in STEP2_WIRINGS for arm in (BASE, a, a + PERM_SUFFIX)]
    if len(rows) > STEP2_BUDGET:
        raise RuntimeError(f'{len(rows)} reads are over step 2\'s {STEP2_BUDGET}')
    return rows


def step3_rows(choice: Optional[Mapping], candidate: Optional[bool], mixtures: bool) -> List[dict]:
    """Step 3's reads (pure): none without a candidate; else megamat on T's wirings with step 2's three arms (12) and each
    held-out panel on the eight wirings with the rung and the base (16 a panel): 60, or 44 with the mixtures' setting
    off."""
    if not choice or candidate is not True:
        return []
    a = arm_name(choice)
    rows = [_row(3, arm, PANEL, w) for w in T_WIRINGS for arm in (BASE, a, a + PERM_SUFFIX)]
    rows += [_row(3, arm, p, w) for p in PANELS if p != MIXTURES or mixtures for w in ALL_WIRINGS for arm in (BASE, a)]
    if len(rows) > STEP3_BUDGET:
        raise RuntimeError(f'{len(rows)} reads are over step 3\'s {STEP3_BUDGET}')
    return rows


def allowed_reads(lock: Mapping) -> List[dict]:
    """The reads the records allow now: step 2's once step 1's score keeps a rung, step 3's once the score's step 2 names
    a candidate."""
    s1 = _read_json(out_dir() / 'step1_score.json') or {}
    if s1.get('lock_core_sha256') != lock_core_sha(lock):
        return []
    choice = s1.get('step2_choice')
    sc = _read_json(out_dir() / 'score.json') or {}
    cand = (sc.get('step2') or {}).get('candidate') if sc.get('lock_core_sha256') == lock_core_sha(lock) else None
    return step2_rows(choice) + step3_rows(choice, cand, mixtures_allowed(lock))


# ---------------------------------------------------------------------------
# the table a read imposes

def rung_table(stage, fits: Mapping[str, Mapping], norm: str, panel: str, glomeruli: Sequence[str],
               names: Optional[Mapping[str, str]] = None, reading: str = 'preset') -> pd.DataFrame:
    """A rung's PN rates on a stage's input for a read (E135's `rung_table` and `kept_stage_table`): on megamat and the
    APL16 input each megamat odor from the fold fit that left it out and every other odor from the fit to all 17; on the
    other panels every odor from the fit to all 17; each fit's rates times its scale factor. Returned on the shared
    `glomeruli` only: the others have no term, and keep the model's own rates. `names` relabels the terms (the
    permuted control)."""
    fold = {o: k for k, f in fits.items() if k != 'all' for o in f['held_out']} if panel in (PANEL, 'apl16') else {}
    cache: Dict[str, pd.DataFrame] = {}
    cols = {}
    for o in stage.odors:
        k = fold.get(o, 'all')
        if k not in cache:
            t = SensTerms.from_dict(fits[k]['terms']).of(glomeruli)
            cache[k] = run_sens(stage, NORMS[norm], t if names is None else t.relabeled(names), reading
                                ) * float(fits[k]['scale'])
        cols[o] = cache[k].loc[list(glomeruli), o]
    return pd.DataFrame(cols)[list(stage.odors)]


def permuted_names(wiring: str, glomeruli: Sequence[str]) -> Dict[str, str]:
    """The permuted control's relabeling on a wiring: E135's `permute_terms` at its `arm_seed` (gains and sensitivities
    move together)."""
    g = list(glomeruli)
    k = np.random.default_rng(AL.arm_seed(wiring)).permutation(len(g))
    return dict(zip(g, [g[i] for i in k]))


def read_table(stage, choice: Mapping, fits: Mapping[str, Mapping], row: Mapping, glomeruli: Sequence[str]
               ) -> Tuple[pd.DataFrame, dict]:
    """A read's table (`rung_table`), held inside what the stage's PNs reach (E135's `clip_table`, ruling 7), on every
    glomerulus of the stage (the ones without a term at the stage's own rates; they are not set), and its record."""
    gl = [g for g in glomeruli if g in stage.glomeruli]
    perm = str(row['arm']).endswith(PERM_SUFFIX)
    names = permuted_names(row['wiring'], gl) if perm else None
    tab = stage.run(reading='preset')
    tab.loc[gl] = rung_table(stage, fits, choice['norm'], row['panel'], gl, names)
    tab, clip = AL.clip_table(tab, stage.rate_bounds(), gl, None, AL.CLIP_POLICY)
    return tab, dict(arm=row['arm'], norm=choice['norm'], rung=choice['rung'], set_glomeruli=gl,
                     set_odors=list(tab.columns), permuted=names, clip=clip,
                     scale={k: float(f['scale']) for k, f in fits.items()})


# ---------------------------------------------------------------------------
# the reads

def runs_table() -> pd.DataFrame:
    """Every lane's rows, the last per tag."""
    fs = [pd.read_csv(p) for p in sorted(out_dir().glob('runs_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def _claim(tag: str, lane: str, reclaim: bool = False) -> bool:
    from experiments import E134_population_baseline as E134R
    return E134R.claim(tag, lane, reclaim=reclaim, root=out_dir())


def _release(tag: str) -> None:
    from experiments import E134_population_baseline as E134R
    E134R.release(tag, root=out_dir())


def lane_identity(panel: str, wiring: str, lane: str, sim, point: Mapping) -> dict:
    """A lane's first read on a panel and wiring: the fitted model without a table returns its saved run (E142's
    `a1_identity`), kept per host and lane. RuntimeError if a saved run is there and is not returned."""
    from experiments import E142_imposed_calyx_runs as E142
    path = out_dir() / f'identity_reads_{_host()}_{lane}.json'
    ids = _read_json(path) or {}
    key = f'{panel}:{wiring}'
    if key in ids and ids[key].get('exact') is not False:
        return dict(ids[key], cached=True)
    rec = E142.a1_identity(panel, wiring, sim, point)
    rec.update(host=_host(), lane=lane, time=_now())
    ids[key] = rec
    _write_json(path, ids)
    if rec.get('exact') is False:
        raise RuntimeError(f'{panel} on {wiring}: the fitted model does not return its saved run on lane {lane}: {rec}')
    return rec


def run_read(row: Mapping, lane: str, lock: Mapping, choice: Mapping, fits: Mapping[str, Mapping], point: Mapping,
             reclaim: bool = False) -> Optional[dict]:
    """One read, claimed (None if claimed elsewhere; the claim is released on failure), as E142 ran its imposed tables on
    the fitted model's own PN stage: the stage built on the panel and wiring (`a1_stage`) and checked against the saved
    run, the arm's table by route 1 (nothing imposed for the base), both response rates held again (`hold_a1`), the
    point built and run at the held parameters, which must give the hold's outputs, and its PN rates checked against
    the table."""
    from experiments import E134_population_baseline as E134R
    from experiments import E142_imposed_calyx_runs as E142
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    tag, panel, wiring = str(row['tag']), str(row['panel']), str(row['wiring'])
    require_no_mixtures(panel, lock)
    if not _claim(tag, lane, reclaim):
        print(f'{LABEL} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    try:
        stage, finfo = E142.a1_stage(panel, wiring, point)
        lane_id = lane_identity(panel, wiring, lane, finfo['sim'], point)
        port = finfo['identity']
        del finfo
        orn = AL.panel_orn(panel)
        table, trec, extra = None, dict(arm=BASE), {}
        if row['arm'] != BASE:
            table, trec = read_table(stage, choice, fits, row, lock['glomeruli'])
            kw, _ = AL.arm_input(stage, table, trec['set_glomeruli'], 1, set_odors=trec['set_odors'])
            extra = dict(pn_rates=AL.input_columns(kw['extra_kws']['pn_rates'], orn))
        ha = E142.hold_a1(wiring, panel, extra, point, f'{LABEL} {tag}')
        h, p0, kws = ha['hold'], dict(ha['p0']), dict(ha['kws'])
        off = {k: kws.get(k) for k, v in point['pn_kws'].items() if float(kws.get(k, np.nan)) != float(v)}
        if off or ('pn_rates' in kws) != (row['arm'] != BASE):
            raise RuntimeError(f"{tag}: the hold's kwargs are not the fitted model's with the arm's table: {off}")
        params, params_off = dict(h['params']), dict(h['params_off'])
        for name in E142.FACTOR_PARAMS.values():
            if float(params[name]) != float(p0[name]):
                raise RuntimeError(f'{tag}: the hold moved {name} ({p0[name]} -> {params[name]})')
        built = AL._build(panel, wiring, params, None, kws)
        out = AL._run(panel, wiring, built, params, params_off)
        ident = AL._hold_identity(panel, wiring, out, h)
        if not ident['exact']:
            raise RuntimeError(f"{tag}: the run at the held parameters is not the hold's: {ident}")
        t_off, t_on, f_off, f_on = ha['targets']
        info = dict(experiment=EXPERIMENT, tag=tag, step=row['step'], arm=row['arm'], panel=panel, wiring=wiring,
                    model=AL.FAMILY, base="the fitted model (E136's arm A1 at the point of its verdict)", reading='held',
                    z=point['z'], **point['pn_kws'], hold_rule=E142.A1_HOLD_RULE, start_params=p0, params=params,
                    params_off=params_off, targets=dict(on=int(t_on), off=int(t_off), frac_on=float(f_on),
                                                        frac_off=float(f_off)),
                    table=trec, stages=list(built.stages), lock_sha256=lock['sha256'], host=_host(), lane=lane,
                    time=_now())
        pn, imposed, sha = None, None, None
        if table is None:
            R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
        else:
            pn = AL.run_pn_check(built, stage, table, trec['set_glomeruli'], trec['set_odors'], strict=True)
            imposed = AL.imposed_run_check(table, AL.e134_pn_rates(out['on']), trec['set_glomeruli'], trec['set_odors'])
            sha = frame_sha256(table)
            info['table_sha256'] = sha
            AL.save_point(tag, out, built, info, table, dirs=read_dirs())
        clip = trec.get('clip') or {}
        rec = dict(tag=tag, step=row['step'], arm=row['arm'], panel=panel, wiring=wiring, norm=trec.get('norm'),
                   rung=trec.get('rung'), **point['pn_kws'],
                   **{k: float(v) for k, v in params.items() if np.isscalar(v)},
                   **{f'off_{k}': float(v) for k, v in params_off.items() if np.isscalar(v)},
                   **E134R._counts_row(out), thr_factor=h['thr_factor'], apl_factor=h['apl_factor'],
                   target_on=int(t_on), target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off),
                   at_bound_thr=h['at_bound_thr'], at_bound_apl=h['at_bound_apl'], hold_n_sims=h['n_sims'],
                   n_set_glomeruli=len(trec.get('set_glomeruli') or []), n_set_odors=len(trec.get('set_odors') or []),
                   clip_n_clipped=clip.get('n_clipped'), clip_share=clip.get('share_clipped'),
                   clip_named=clip.get('named'), pn_check_max_set_hz=None if pn is None else pn['max_abs_diff_set'],
                   pn_check_max_unset_hz=None if pn is None else pn['max_abs_diff_unset'],
                   imposed_check_max_hz=None if imposed is None else imposed['max_abs_diff_hz'], **AL.stage_rates(out),
                   table_sha256=sha, input_sha256=frame_sha256(built.orn), lane_identity_exact=lane_id.get('exact'),
                   lock_core_sha256=lock_core_sha(lock), seconds=round(time.time() - t0, 1), host=_host(), lane=lane,
                   time=_now(), **{k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))})
        prov_path = out_dir() / f'provenance_reads_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(script=SCRIPT, lane=lane, reads={})
        prov['reads'][tag] = dict(info=info, table=trec, pn_check=pn, imposed_check=imposed, hold_identity=ident, lane_identity=lane_id,
                                  port_identity=port, at_bound=dict(thr=h['at_bound_thr'], apl=h['at_bound_apl']),
                                  model=H.model_provenance(orn_deltas=built.orn))
        _write_json(prov_path, prov)
        E134R._append_csv(out_dir() / f'runs_{_host()}_{lane}.csv', _js(rec))
        print(f"{LABEL} {tag}: {rec['seconds']:.0f} s; response rate {rec['rate_on']:.4f} with APL on, "
              f"{rec['rate_off']:.4f} with APL off (fractions of KCs); {clip.get('n_clipped', 0)} rates clipped",
              flush=True)
        return rec
    except BaseException:
        _release(tag)
        raise
    finally:
        gc.collect()


# ---------------------------------------------------------------------------
# the verdicts and the outcome (pure)

def changes_of(arm: Mapping[str, float], base: Mapping[str, float], wirings: Sequence[str]) -> Optional[dict]:
    """Per wiring the arm's value less the base's, their mean and standard error (the SD over the wirings over the root
    of their number); None while a wiring is missing on either side."""
    if any(w not in arm or w not in base for w in wirings):
        return None
    d = {w: float(arm[w]) - float(base[w]) for w in wirings}
    x = np.array(list(d.values()))
    return dict(changes=d, change=float(x.mean()), se=float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0)


def megamat_gate(stage_error: Optional[Mapping], stages: Mapping[str, Optional[Mapping]],
                 spreads: Mapping[str, float], bar: float = BAR) -> dict:
    """The gate on megamat (pure on `changes_of`, against the held-out half): 'passes' where megamat's stage error falls
    by more than `bar` (the mean over the wirings) and no megamat stage rises by more than its own spread. A near-tie:
    the wirings lie on both sides of the bar, or the mean is within two standard errors of it. None while unread."""
    if stage_error is None or any(stages.get(s) is None for s in STAGES):
        return dict(passes=None, falls=None, stages_worse=None, read=False)
    ch = float(stage_error['change'])
    below = [x < -bar for x in stage_error['changes'].values()]
    worse = [s for s in STAGES if float(stages[s]['change']) > float(spreads[s])]
    return dict(passes=bool(ch < -bar and not worse), falls=bool(ch < -bar), change=ch, se=float(stage_error['se']),
                bar=bar, stages_worse=worse, stage_changes={s: float(stages[s]['change']) for s in STAGES}, read=True,
                near_tie=bool((any(below) and not all(below)) or abs(ch + bar) <= SE_TIMES * float(stage_error['se'])))


def holds_verdict(on_t: Mapping, panels: Mapping[str, Optional[Mapping]], bars: Mapping[str, float],
                  bands_left: Optional[Sequence[str]], mixtures: bool) -> dict:
    """Whether a candidate holds (pure): the gate passes on T's wirings too (`megamat_gate`), no held-out panel's KC-soma
    error rises beyond its own spread over the eight wirings, and no realism band is left that the base keeps. 'holds'
    is False as soon as one fails, None while something it needs is unread; with the mixtures' setting off it is never
    True ('waits' names them)."""
    keys = ['/'.join(k) for k in PANEL_KEYS]
    worse = [k for k in keys if panels.get(k) is not None and float(panels[k]['change']) > float(bars[k])]
    unread = [k for k in keys if panels.get(k) is None]
    waits = ([] if on_t.get('read') else ["megamat on T's wirings"]) + unread + \
        ([] if bands_left is not None else ['the realism bands'])
    fails = on_t.get('passes') is False or bool(worse) or bool(bands_left)
    return dict(holds=False if fails else None if waits else True, on_T=on_t.get('passes'), panels_worse=worse,
                bands_left=None if bands_left is None else list(bands_left), waits=waits,
                mixtures='read' if mixtures else "not read: the lock's setting is off")


def outcome_letter(identity_ok: Optional[bool], any_kept: Optional[bool], candidate: Optional[bool],
                   holds: Optional[bool]) -> dict:
    """The entry's outcome, the first of (z), (d), (c), (b), (a) that applies (pure); None, with what it waits for,
    where the record does not reach."""
    def r(letter, waits=None):
        return dict(letter=letter, words=OUTCOMES.get(letter), waits_for=waits)
    if identity_ok is None:
        return r(None, 'step 0')
    if not identity_ok:
        return r('z')
    if any_kept is None:
        return r(None, 'step 1')
    if not any_kept:
        return r('d')
    if candidate is None:
        return r(None, 'step 2')
    if not candidate:
        return r('c')
    if holds is None:
        return r(None, 'step 3')
    return r('a' if holds else 'b')


OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails',
    'd': "no rung is kept: at the dendrites a sensitivity per glomerulus adds nothing to the measured gains, at either "
         "site",
    'c': "a rung is kept and megamat's stage error does not fall beyond the bar: a description of the recorded step, and "
         "no base",
    'b': 'a candidate that is megamat only',
    'a': 'a candidate that holds: it goes to Tom and Yang with its values listed',
    'e': 'beside: whether the fitted values follow the published order, and whether the terminals already show a '
         'sensitivity',
}


# ---------------------------------------------------------------------------
# the lock

VOLATILE: Tuple[str, ...] = ('time', 'host', 'sha256', 'previous_lock_sha256', 'mixtures_panel')

MIXTURES_SETTING: Dict[str, object] = dict(
    allowed=True, authorized=dict(who='Tom', when='2026-12-31 11:29 (hal\'s terminal; docs/decisions.md)',
                                  words="yes, he just helped me draw the ROIs. it's my data."),
    what=("whether step 3 lists, runs and scores the control / kiwi mixture input (olfsysm's natmix_orn_deltas()). With "
          "'allowed' false no part opens that table; turning it either way changes nothing else in the lock, and step "
          "1's records stand"))

DEFINITIONS: Dict[str, str] = {
    'lateral signal': "L(t) = 0.25 inhA + 0.75 inhB, the model's own (olfsysm's two inhibition traces, tau 0.1 and 0.4 "
                      "s, from the summed recorded input), in E135's port",
    'presynaptic form': 'the drive of PN g times pn_inhsc / (pn_inhadd + s_g L); the model has s_g = 1; 0 <= s_g <= 4',
    'postsynaptic form': "q_g L subtracted from PN g's rate after its curve, in the PN equation's target; the model has "
                         "q_g = 0; 0 <= q_g <= 0.05. The bound: at 0.05 the largest window-mean L over megamat's odors "
                         "(3914) takes 196 Hz from the target, the whole of the curve's 200 Hz",
    'rungs': "on E135's 28 shared glomeruli, at the family's and at the fitted model's normalization: G, E135's measured "
             'gains; S, G with s_g fitted; Q, G with q_g fitted; H, G with s_g = c x the published value over the '
             "shared glomeruli's mean, c fitted. Every other glomerulus keeps the model's own PN",
    'kept': "E135's rule: the held-out matrix error (the mean of the two directions, E135's keep reading) lower than G's "
            "by more than two standard errors of the paired difference over resampled flies, and no higher in either "
            'direction; and the gain over G above that of at least 19 of 20 fits to dendrites with permuted odor labels '
            'and of 19 of 20 deals of the fitted values to other glomeruli. Strength by odor beside',
    'megamat gate': "a candidate: megamat's stage error (one-fly units, strength by odor, the held-out half) under the "
                    "base's by more than 0.063, the mean over the hemibrain's wiring and the re-draw M1, with no megamat "
                    'stage above its base by more than its own spread',
    'holds': "the gate passes on T's four wirings as well, no held-out panel's KC-soma error rises beyond its own spread "
             'over the eight wirings, and the rung leaves no realism band that the base keeps',
}

CHOICES: Dict[str, str] = {
    'measured gains': "G is E135's R2m rule (the measured gain over the stage's own) at the rung's normalization held "
                      "fixed: E135's own R2m sat on its refitted global parameters, a different one per fold. Step 0 "
                      "checks the port on E135's saved R0 and R2m at E135's parameters; G is new at both normalizations",
    'fitted normalization': "E135 saved no stage at the fitted model's normalization. The identity there is bit for bit "
                            "against E135's own port, against the PN rates of the fitted model's saved megamat run and "
                            "against the strength errors of record",
    'glomeruli outside the 28': "s = 1, q = 0 and gain 1; in steps 2 and 3 their PN rates are the model's own (not set, "
                                "and not rescaled)",
    'fit': "E135's `fit_gains` with the value in the gain's place: its loss, L-BFGS-B from the model's value (s = 1, "
           'q = 0), rates interpolated from one batched run over 81 grid values and run exactly at the end; one start',
    'permuted labels': "E135's convention for its lateral terms: the gains stay the real fits', only s or q (or H's "
                       'scale) is fitted to the permuted dendrites, read on the real held-out flies and odors; the same '
                       '20 permutations for every rung and normalization',
    'deals': "the cross-fit's own values dealt among the 28 (the same deal in every fold and direction), the gains left "
             'in place, nothing refitted',
    'step 2 rung': "if several rungs are kept: one at the fitted model's normalization first, then the lowest held-out "
                   'matrix error',
    'tables': "E135's ruling 5: fits to all seven PN flies; each megamat odor from the fold fit that left it out, others "
              "from the fit to all 17; one factor per fit that holds the table's pooled SD at the fitted model's own "
              "stage's; clipped inside the PNs' reach",
    'permuted table': "E135's `permute_terms`: gains and sensitivities move together, one permutation per wiring",
    're-draw': 'M1, as in E195, E199 and E202',
    'gate over two wirings': 'the mean of the two; wirings on both sides of the bar are named a near-tie',
    'terminals': "z is the summed terminal response without the glomerulus's own; the full sum (E135's) and the sum of "
                 "Hallem's own rates beside. 'Differs' where p <= 0.05 for a slope per glomerulus against one common slope, "
                 "permuting the common fit's residuals over the odors",
    'order test': "on S's fit to all seven flies and all 17 odors, at each normalization, the halves beside; VM7 is the "
                  'mean of VM7d and VM7v; found where every testable extreme lies on its side and p <= 0.05 over 10,000 '
                  "deals. With rung H's table also the Spearman ρ of S's values with the published ones over the glomeruli "
                  'both have, its p over 10,000 deals',
    'control mixtures in megamat\'s units': "beside, by E203's reader; the reading of record (as uploaded) enters 'holds'",
    'resting rates': "beside, no rule: step1_values.csv gives each PN's rate before the odor at its fitted value. s scales "
                     "the lateral signal at rest as well: at the family's normalization s = 0 leaves the 28 PNs at rest "
                     "at 146 to 160 Hz (the model's own s = 1: 8 to 22 Hz; at the fitted model's normalization 10 to 19 "
                     "Hz against 6 to 16 Hz). A value that needs such a rest is named with the realism points",
    'numpy kernels': "recorded, not required: the identities allow 1e-9 Hz between hosts, and say whether they are "
                     'exact',
}

OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='kept_in_both_directions',
         text="The entry says \"under G's by more than twice its standard error, in both directions\". E135's rule, which "
              "it names, asks more than two standard errors of the mean over the directions and no rise in either. Read "
              "literally, the entry asks two standard errors in each. E135's decides here; the literal reading is "
              "computed beside ('kept_each_direction'), and a rung on which they differ is named in the score. The literal "
              "one is the stricter: where they differ it would make (c), (b) or (a) a (d)."),
    dict(id='named_extremes_not_recorded',
         text="V and DC4 are not among E135's 28 shared glomeruli, so no value is fitted for them. The order test can "
              "read only VA3 (high) and VM7 above DL5: two of the four extremes, and neither of the insensitive ones."),
    dict(id='family_normalization_in_step_2',
         text="If only a rung at the family's normalization is kept, its table under the fitted model's calyx also "
              "changes the normalization of the 28, not only their sensitivity. The read is allowed and the score names "
              "it ('crosses_normalizations')."),
    dict(id='rung_h', text="Rung H waits for the lab's table (data/hong_wilson_2015_sensitivity/"
                           "glomerulus_sensitivity.csv in the shared directory). Without it (d) is said of S and Q only."),
)


def locked_constants() -> dict:
    """The code's constants as the lock holds them."""
    return _js(dict(
        norms=NORMS, rungs=RUNGS, s_bounds=S_BOUNDS, q_bounds=Q_BOUNDS, model_value=MODEL_VALUE, n_grid=N_GRID,
        grid_base=GRID_BASE, fit_eps=FIT_EPS, fit_maxiter=FIT_MAXITER, at_bound=AT_BOUND, n_perm=N_PERM, n_deal=N_DEAL,
        min_exceeded=MIN_EXCEEDED, seed=SEED, tags=[PERM_TAG, DEAL_TAG, ORDER_TAG, HALLEM_TAG], readings=READINGS,
        keep_se_mult=AL.KEEP_SE_MULT, n_boot_keep=AL.N_BOOT_KEEP, order=ORDER, n_order=N_ORDER, order_alpha=ORDER_ALPHA,
        hallem=[N_HALLEM_PERM, N_HALLEM_BOOT, HALLEM_ALPHA, HALLEM_MIN_ODORS],
        tolerances=dict(hz=IDENTITY_TOL_HZ, point=IDENTITY_TOL_POINT, run_hz=IDENTITY_TOL_RUN_HZ,
                        record=IDENTITY_TOL_RECORD),
        published=dict(file=PUBLISHED_FILE, columns=PUBLISHED_COLUMNS, optional=PUBLISHED_OPTIONAL,
                       min_shared=PUBLISHED_MIN_SHARED),
        bar=BAR, se_times=SE_TIMES, step2_wirings=STEP2_WIRINGS, t_wirings=T_WIRINGS, panels=PANELS,
        panel_keys=['/'.join(k) for k in PANEL_KEYS], budgets=dict(step2=STEP2_BUDGET, step3=STEP3_BUDGET)))


def lock_core_sha(lock: Mapping) -> str:
    """The sha256 of what the lock fixes: everything but VOLATILE (the mixtures' setting may change without step 1 being
    made again)."""
    return _sha_text(json.dumps(_js({k: v for k, v in lock.items() if k not in VOLATILE}), sort_keys=True))


def lock_contents() -> dict:
    """The lock: the constants, the definitions, the choices, the open points, E135's glomeruli, halves and folds, the
    spreads of record, the inputs' sha256 and the mixtures' setting."""
    from experiments import E190_glomerulus_apl_site_fits as E190
    from experiments import E191_apl_output_maps as E191
    e = AL.read_lock()
    _, _, hallem = hallem_tables()
    inputs = {f'results/{E135}/{n}': _sha256(H.results_dir(E135) / n) for n in ('step1_tables.csv', 'step1_fits.json',
                                                                               'step1_rungs.csv')}
    inputs.update({f'olfsysm preprocessed_hallem/{p.name}': _sha256(p) for p in hallem})
    inputs['experiments/E135_lock.json'] = _sha256(AL.LOCK_COPY)
    lines = shared_file(ENTRY_FILE).read_text().split('\n')
    a = next(i for i, x in enumerate(lines) if '**E207 ' in x)
    b = next(i for i, x in enumerate(lines) if i > a and '**E208 ' in x)
    return _js(dict(
        experiment=EXPERIMENT, status=STATUS_FINAL, script=SCRIPT, planner=PLANNER,
        entry=dict(file=ENTRY_FILE, sha256=_sha_text('\n'.join(lines[a:b]).strip())), constants=locked_constants(),
        definitions=DEFINITIONS, choices=CHOICES, open_points=list(OPEN_POINTS), outcomes=OUTCOMES,
        glomeruli=list(e['glomeruli']), halves=e['halves'], folds=e['folds'],
        directions=[list(d) for d in e.get('directions', AL.DIRECTIONS)],
        stage_spreads=E190.STAGE_BARS, panel_spreads={'/'.join(k): v for k, v in E191.PANEL_HOLD_BARS.items()},
        inputs_sha256=inputs, mixtures_panel=MIXTURES_SETTING, concentrations=[
            "megamat is at 10^-3 on both sides; Hallem's rates are at 10^-2", H.APPROX_CONC_NOTE],
        time=_now(), host=_host()))


def write_lock() -> dict:
    """The lock written to experiments/E207_lock.json, to commit before step 0; refused once a record of step 0 or step 1
    stands under a lock whose content differs."""
    rec = lock_contents()
    old = _read_json(LOCK_COPY)
    if old and old.get('status') == STATUS_FINAL:
        if lock_core_sha(old) != lock_core_sha(rec) and has_records():
            raise RuntimeError('records exist under the lock as it is: it is not written again')
        rec['previous_lock_sha256'] = _sha256(LOCK_COPY)
    _write_json(LOCK_COPY, rec)
    print(f'{LOCK_COPY.name}: sha256 {_sha256(LOCK_COPY)}; commit it, then --part copy-lock', flush=True)
    return rec


def has_records() -> bool:
    """Whether step 0 or a piece of step 1 is recorded (nothing is created by asking)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.shared_dir() / 'results' / EXPERIMENT
    return (d / 'step0.json').exists() or any(d.glob('step1/*.json'))


def check_lock(lock: Mapping) -> None:
    """PermissionError unless the lock is final, ValueError unless its constants are the code's."""
    if lock.get('status') != STATUS_FINAL:
        raise PermissionError(f"{LOCK_COPY.name} is a {lock.get('status')}: no part runs under it")
    a, b = lock.get('constants') or {}, locked_constants()
    bad = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def committed_lock(check_git: bool = True) -> dict:
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    lock = json.loads(LOCK_COPY.read_text())
    check_lock(lock)
    return lock


def require_lock(check_git: bool = True) -> dict:
    """The committed lock, final, its constants the code's and results/.../lock.json the same bytes; its sha256 in
    'sha256'. PermissionError otherwise."""
    lock = committed_lock(check_git)
    p = out_dir() / LOCK_NAME
    if not p.exists() or p.read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{p} is not {LOCK_COPY.name}: run --part copy-lock')
    lock['sha256'] = _sha256(LOCK_COPY)
    return lock


def copy_lock(check_git: bool = True) -> str:
    """The committed lock's bytes to results/.../lock.json. Another lock there is replaced only before any record exists,
    or where the two differ in VOLATILE entries alone."""
    lock = committed_lock(check_git)
    p = out_dir() / LOCK_NAME
    if p.exists() and p.read_bytes() != LOCK_COPY.read_bytes() and has_records() and \
            lock_core_sha(json.loads(p.read_text())) != lock_core_sha(lock):
        raise PermissionError(f'records exist under {p}, which fixes other things than {LOCK_COPY.name}: not replaced')
    _write_text(p, LOCK_COPY.read_text())
    return _sha256(p)


def dirty_files(files: Sequence[str] = CODE_FILES) -> str:
    """`git status --porcelain` of `files` in this checkout."""
    return subprocess.run(['git', '-C', str(H.HERE), 'status', '--porcelain', '--', *files], capture_output=True,
                          text=True, timeout=60, check=True).stdout.strip()


def require_ready(part: str) -> dict:
    """What a part that writes records needs: the lock (`require_lock`), the read path's files without uncommitted
    changes, and, for the parts after step 0 but the score (which says so), its identities passed under this lock.
    Returns the lock."""
    lock = require_lock()
    dirty = dirty_files()
    if dirty:
        raise PermissionError(f'the checkout has uncommitted changes to the read path; commit them first:\n{dirty}')
    if part not in ('step0', 'score'):
        s0 = _read_json(out_dir() / 'step0.json')
        if s0 is None:
            raise PermissionError('step 0 has not run (--part step0)')
        if s0.get('lock_core_sha256') != lock_core_sha(lock):
            raise PermissionError('step 0 was made under another lock: make it again')
        if s0['identities'].get('ok') is not True:
            raise PermissionError('an identity failed: outcome (z), nothing further runs')
    return lock


def run_record(lock: Mapping, t0: float) -> dict:
    from experiments import E205_pn_stage_fall as E205
    return dict(script=SCRIPT, lock_sha256=lock.get('sha256'), lock_core_sha256=lock_core_sha(lock), host=_host(),
                time=_now(), seconds=round(time.time() - t0, 1), threads=os.environ.get('OMP_NUM_THREADS'),
                numpy_kernels=E205.numpy_kernels(), **H.code_commits())


def _provenance(part: str, rec: Mapping) -> None:
    p = out_dir() / 'provenance.json'
    cur = _read_json(p) or dict(script=SCRIPT, parts={})
    cur['parts'][part] = rec
    _write_json(p, cur)


# ---------------------------------------------------------------------------
# the parts

def terminal_reads(n_perm: int = N_HALLEM_PERM, n_boot: int = N_HALLEM_BOOT) -> Dict[str, dict]:
    """`terminals_against_hallem` on megamat's ORN flies (dF/F), with each of the three sums."""
    flies = AL.recorded_stage(AL.ORN_KEY, 'dff')
    gl = sorted(set().union(*[set(t.index) for t in flies.values()]))
    orn = AL.fly_stack(flies, gl, AL.MEGAMAT_ODORS)
    x, _, _ = hallem_tables()
    return {k: terminals_against_hallem(orn, gl, AL.MEGAMAT_ODORS, x, n_perm, n_boot, summed=k)
            for k in ('terminals, without its own', 'terminals', 'Hallem')}


def same_stage(a, b) -> dict:
    """Whether two PN stages hold the same inputs: glomeruli in order, odors, deltas, spontaneous rates, parameters."""
    rec = dict(glomeruli=a.glomeruli == b.glomeruli, odors=set(a.odors) == set(b.odors),
               parameters=dataclasses.asdict(a.sp) == dataclasses.asdict(b.sp))
    if rec['glomeruli'] and rec['odors']:
        rec['delta_max_diff'] = _max_diff(a.delta, b.delta[a.odors])
        rec['spont_max_diff'] = _max_diff(a.spont, b.spont)
    rec['ok'] = bool(rec['glomeruli'] and rec['odors'] and rec['parameters'] and rec['delta_max_diff'] <= 1e-12 and
                     rec['spont_max_diff'] <= 1e-12)
    return rec


def part_step0(dry: bool = False) -> dict:
    """Step 0. The family's megamat stage from an olfsysm build (E135's `family_stage`, which checks the port against
    olfsysm's own layers; checked again at the fitted model's normalization), the same stage put together without a build
    (`stage_of_port`) beside it, the identities, and the terminals against Hallem's rates. With `dry` only the stage
    without a build is used, no lock is asked for, and the record goes to this host's outputs/ folder."""
    t0 = time.time()
    lock = {} if dry else require_ready('step0')
    port = stage_of_port()
    rec: dict = dict(dry=bool(dry))
    if dry:
        stage = port
    else:
        stage, info = AL.family_stage(PANEL, 'real', purpose=LABEL)
        rec['build'] = dict(family=info['identity'], stage_without_build=same_stage(stage, port),
                            fitted=stage.check_identity(info['mp'], info['rv'], params=NORMS['fitted']))
        del info
        gc.collect()
    ctx = step1_context(stage)
    rec['identities'] = identities(ctx)
    if not dry:
        rec['identities']['ok'] = bool(rec['identities']['ok'] and rec['build']['stage_without_build']['ok'])
    reads = terminal_reads()
    rec['terminals'] = {k: {a: b for a, b in v.items() if a != 'rows'} for k, v in reads.items()}
    rows = pd.DataFrame([dict(summed=k, **r) for k, v in reads.items() for r in v['rows']])
    sr = stage_record(stage)
    rec['stage_sha256'] = sr['sha256']
    rec.update(run_record(lock, t0))
    d = local_dir('step0_dry') if dry else out_dir()
    _write_json(d / STAGE_FILE, sr)
    _write_csv(d / 'terminals_hallem.csv', rows)
    _write_json(d / 'step0.json', rec)
    if not dry:
        _provenance('step0', dict(run_record(lock, t0), model=H.model_provenance(orn_deltas=stage.delta)))
    i, e = rec['identities'], rec['terminals']['terminals, without its own']
    print(f"{LABEL} step 0{' (dry)' if dry else ''}: identities {'pass' if i['ok'] else 'FAIL: outcome (z)'} (the port "
          f"against E135's own, largest difference {i['port']['max_abs_diff_hz']:g} Hz over {i['port']['n']} checks; "
          f"E135's saved tables {max(r['max_abs_diff_table'] or 0 for r in i['e135']['rows']):g} Hz); "
          f"terminals: a slope per glomerulus p = {e['heterogeneity_p']:.3f}, the common slope {e['common_beta']:+.3f} "
          f"per SD of summed input, p = {e['common_p']:.3f}; {rec['seconds']:.0f} s; {d}", flush=True)
    return rec


def load_stage(lock: Mapping):
    """Step 0's stage record as E135's `PNStage`; RuntimeError where it is not the one step 0 checked."""
    s0, rec = _read_json(out_dir() / 'step0.json'), _read_json(out_dir() / STAGE_FILE)
    if rec is None or rec['sha256'] != s0['stage_sha256']:
        raise RuntimeError(f"{STAGE_FILE} is not step 0's")
    return stage_from(rec)


def published_record(glomeruli: Sequence[str]) -> Tuple[Optional[Dict[str, float]], Optional[dict]]:
    """Rung H's weights and the table's record, or (None, None) while there is no table."""
    t = published_values(glomeruli)
    if t is None:
        return None, None
    have = set(t.glomerulus)
    return published_weights(t, glomeruli), dict(
        file=PUBLISHED_FILE, sha256=_sha256(published_path()), n=len(t),
        not_listed=[g for g in glomeruli if g not in have], values={r.glomerulus: float(r.sensitivity)
                                                                    for r in t.itertuples()})


def piece_done(piece: Piece, lock: Mapping, stage_sha: str, published_sha: Optional[str]) -> bool:
    """Whether a piece's record stands; RuntimeError where one was made under another lock, stage or published table."""
    rec = _read_json(piece_path(piece))
    if rec is None:
        return False
    want = dict(lock_core_sha256=lock_core_sha(lock), stage_sha256=stage_sha,
                published_sha256=published_sha if piece.rung == 'H' else None)
    bad = [k for k, v in want.items() if rec.get(k) != v]
    if bad:
        raise RuntimeError(f'{piece_path(piece)} was made under another {bad}: move it away first')
    return True


def part_step1(lane: str, only: Optional[Sequence[str]] = None, reclaim: bool = False) -> int:
    """A lane of step 1: takes, one at a time and by claim, the pieces no other lane has (`planned_pieces`; `only`: those
    whose name holds one of the strings), until none it can run is left. Resumable: a finished piece is its json. A deal
    waits for its rung's cross-fit. Returns how many it ran."""
    lock = require_ready('step1')
    s0 = _read_json(out_dir() / 'step0.json')
    stage = load_stage(lock)
    weights, pub = published_record(lock['glomeruli'])
    psha = None if pub is None else pub['sha256']
    pieces = [p for p in planned_pieces(weights is not None) if not only or any(x in p.name for x in only)]
    cells, n = None, 0
    progress = True
    while progress:
        progress = False
        for p in pieces:
            if piece_done(p, lock, s0['stage_sha256'], psha):
                continue
            if p.kind == 'deal' and not piece_done(Piece(p.norm, p.rung, 'cross'), lock, s0['stage_sha256'], psha):
                continue
            if not _claim(f'step1_{p.name}', lane, reclaim):
                continue
            t0 = time.time()
            try:
                if cells is None:
                    cells = Cells(step1_context(stage, lock_e135(lock)), weights)
                rec = dict(piece=p.name, norm=p.norm, rung=p.rung, kind=p.kind, index=list(p.index), lane=lane,
                           **run_piece(cells, p), stage_sha256=s0['stage_sha256'],
                           published_sha256=psha if p.rung == 'H' else None, **run_record(lock, t0))
                _write_json(piece_path(p), rec)
            except BaseException:
                _release(f'step1_{p.name}')
                raise
            n += 1
            progress = True
            print(f"{_now()} {LABEL} step 1: {p.name}, {rec['seconds']:.0f} s", flush=True)
    left = [p.name for p in pieces if not piece_path(p).exists()]
    print(f'{LABEL} step 1, lane {lane}: {n} pieces run; {len(left)} of {len(pieces)} not done'
          f"{': ' + ', '.join(left) if left else ''}", flush=True)
    return n


def lock_e135(lock: Mapping) -> dict:
    """E135's committed lock, checked to hold the glomeruli, halves and folds this lock quotes."""
    e = AL.read_lock()
    bad = [k for k in ('glomeruli', 'halves', 'folds') if _js(e[k]) != lock[k]]
    if bad:
        raise RuntimeError(f"E135's lock and this one differ in {bad}")
    return e


def load_pieces(lock: Mapping) -> Tuple[Dict[str, dict], Optional[dict]]:
    """Every planned piece's record by name, and the published table's; RuntimeError while one is missing."""
    s0 = _read_json(out_dir() / 'step0.json')
    weights, pub = published_record(lock['glomeruli'])
    psha = None if pub is None else pub['sha256']
    pieces = planned_pieces(weights is not None)
    left = [p.name for p in pieces if not piece_done(p, lock, s0['stage_sha256'], psha)]
    if left:
        raise RuntimeError(f'step 1 has {len(left)} pieces to run: {left}')
    return {p.name: _read_json(piece_path(p)) for p in pieces}, pub


def value_rows(cross: Mapping, fits: Mapping, norm: str, rung: str, glomeruli: Sequence[str],
               published: Optional[Mapping] = None) -> List[dict]:
    """A rung's fitted values: from the fit to all flies and odors, the mean over each half's six fold fits, and at
    which bound (Hz per unit of L for q; s has no unit), with the PN's resting rate it implies (Hz)."""
    w = WHICH[rung]
    fa = fits['all']
    per = {d.split('->')[0]: cross[d]['folds'] for d in AL._directions_of(cross)}
    pv = (published or {}).get('values') or {}
    return [dict(norm=norm, rung=rung, which=w, glomerulus=g, value=fa['values'][g],
                 **{f'value_{h}': float(np.mean([f['values'][g] for f in fs])) for h, fs in per.items()},
                 at_bound=fa['at_bounds'].get(g, ''),
                 folds_at_bound=sum(g in f['at_bounds'] for fs in per.values() for f in fs), gain=fa['gains'].get(g, 1.0),
                 resting_hz=fa['resting_hz'][g], published=pv.get(g)) for g in glomeruli]


def score_step1(P: Mapping[str, Mapping], glomeruli: Sequence[str], pub: Optional[Mapping] = None,
                need: int = MIN_EXCEEDED) -> Tuple[dict, List[dict], List[dict]]:
    """Step 1's score on every piece's record (pure): (the record, the rungs' rows, the values' rows)."""
    rungs = [r for r in RUNGS if r != 'G' and (r != 'H' or pub is not None)]
    kept, rows, vals, order, halves, listed = {}, [], [], {}, {}, {}
    for n in NORM_NAMES:
        g = P[f'{n}_G_cross']['cross']
        for r in ('G', *rungs):
            x = P[f'{n}_{r}_cross']['cross']
            ds = AL._directions_of(x)
            row = dict(norm=n, rung=r, **{f'matrix_{rd}': x['by_reading'][rd]['point'] for rd in READINGS},
                       **{f'matrix_{d}': x[d]['by_reading'][READINGS[0]]['point'] for d in ds},
                       strength=float(np.mean([x[d]['by_reading'][READINGS[0]]['views']['strength'] for d in ds])))
            if r != 'G':
                pm = [c for p in planned_pieces(True) if (p.norm, p.rung, p.kind) == (n, r, 'perm')
                      for c in P[p.name]['controls']]
                dl = P[f'{n}_{r}_deal']['controls']
                k = {rd: kept_rule(x, g, pm, dl, rd, need) for rd in READINGS}
                kept[(n, r)] = k
                a = k[READINGS[0]]
                row.update(gain_over_G=a['gain'], se=a['se'], flies_and_odors=a['flies_and_odors'],
                           above_permuted=a['above_permuted'], above_deals=a['above_deals'], kept=a['kept'],
                           kept_each_direction=a['kept_each_direction'], kept_beside_reading=k[READINGS[1]]['kept'])
                vr = value_rows(x, P[f'{n}_{r}_all']['fits'], n, r, glomeruli, pub)
                vals += vr
                v = pd.DataFrame(vr)
                hs = [c for c in v if c.startswith('value_')]
                if v[hs].nunique().min() > 1:
                    halves[f'{n}_{r}'] = float(stats.spearmanr(v[hs[0]], v[hs[1]]).correlation)
                if r == 'S':
                    order[n] = {c: order_test(dict(zip(v.glomerulus, v[c]))) for c in ('value', *hs)}
                    if pub is not None:
                        listed[n] = {c: published_order(dict(zip(v.glomerulus, v[c])), pub['values'])
                                     for c in ('value', *hs)}
            rows.append(row)
    main = {k: v[READINGS[0]] for k, v in kept.items()}
    rec = dict(rungs_read=['G', *rungs], rung_h='read' if pub else f'off: no {PUBLISHED_FILE}', published=pub,
               kept={f'{n}_{r}': v for (n, r), v in kept.items()}, any_kept=any(v['kept'] for v in main.values()),
               any_kept_each_direction=any(v['kept_each_direction'] for v in main.values()),
               rules_differ=[f'{n}_{r}' for (n, r), v in main.items() if v['kept'] != v['kept_each_direction']],
               readings_differ=[f'{n}_{r}' for (n, r), v in kept.items() if v[READINGS[0]]['kept'] !=
                                v[READINGS[1]]['kept']],
               step2_choice=step2_choice(main), order=order, published_order=listed, halves_rho_of_values=halves,
               rows=rows)
    return rec, rows, vals


def part_step1_score() -> dict:
    """Step 1's score, once every piece is done: "kept" per rung and normalization in both of E135's readings, the rung
    step 2 reads, the order test on S's fitted values, and the values listed beside the published ones."""
    t0 = time.time()
    lock = require_ready('step1-score')
    P, pub = load_pieces(lock)
    rec, rows, vals = score_step1(P, list(lock['glomeruli']), pub)
    rec.update(run_record(lock, t0))
    _write_csv(out_dir() / 'step1_rungs.csv', pd.DataFrame(rows))
    _write_csv(out_dir() / 'step1_values.csv', pd.DataFrame(vals))
    _write_json(out_dir() / 'step1_score.json', rec)
    _provenance('step1-score', run_record(lock, t0))
    print(pd.DataFrame(rows).to_string(index=False), flush=True)
    print(f"{LABEL} step 1: kept {[k for k, v in rec['kept'].items() if v[READINGS[0]]['kept']] or 'none'}; two "
          f"standard errors in each direction would change {rec['rules_differ'] or 'none'}; step 2 reads "
          f"{rec['step2_choice']}", flush=True)
    return rec


def part_diagnostics() -> pd.DataFrame:
    """Beside, not of record: every rung on the diagnostic odors (`diagnostic_errors`)."""
    t0 = time.time()
    lock = require_ready('diagnostics')
    P, _ = load_pieces(lock)
    fits = {(x['norm'], x['rung']): x['fits'] for x in P.values() if x['kind'] == 'all'}
    df = pd.DataFrame(diagnostic_errors(load_stage(lock), fits))
    d = (df.strength - df.strength_of_E200).abs()
    _write_csv(out_dir() / 'diagnostics.csv', df)
    _write_json(out_dir() / 'diagnostics.json', dict(
        words="beside, not of record: strength by odor and matrix errors in one-fly units on 24 weak diagnostic odors, "
              "to which nothing is fitted", largest_difference_from_E200=float(d.max()), n_compared=int(d.notna().sum()),
        rows=df.to_dict('records'), **run_record(lock, t0)))
    _provenance('diagnostics', run_record(lock, t0))
    print(df.to_string(index=False), flush=True)
    return df


def part_list() -> List[dict]:
    """What is done, claimed and open: step 1's pieces and the reads the gates allow now."""
    lock = require_lock()
    weights, _ = published_record(lock['glomeruli'])
    claimed = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').is_dir() else set()
    done = set(runs_table()['tag'].astype(str))
    rows = [dict(what=p.name, state='done' if piece_path(p).exists() else
                 'claimed' if f'step1_{p.name}' in claimed else 'open') for p in planned_pieces(weights is not None)]
    rows += [dict(what=r['tag'], state='done' if r['tag'] in done else 'claimed' if r['tag'] in claimed else 'open')
             for r in allowed_reads(lock)]
    print(pd.DataFrame(rows).to_string(index=False), flush=True)
    print(f"rung H: {'on' if weights else 'off, no ' + PUBLISHED_FILE}; the mixtures' setting: "
          f"{'on' if mixtures_allowed(lock) else 'off'}", flush=True)
    return rows


def part_read(lane: str, tags: Optional[Sequence[str]] = None, reclaim: bool = False) -> int:
    """A lane of steps 2 and 3: the allowed reads (`allowed_reads`) no other lane has claimed, one at a time. Returns how
    many it ran; after step 2's six, `--part score` says whether step 3 opens."""
    from experiments import E134_population_baseline as E134R
    from experiments import E142_imposed_calyx_runs as E142
    lock = require_ready('read')
    AL.require_e134_gate()
    E134R.check_wirings()
    rows = [r for r in allowed_reads(lock) if not tags or r['tag'] in set(tags)]
    if not rows:
        print(f'{LABEL}: no read is allowed (no kept rung, or no score yet)', flush=True)
        return 0
    point = E142.a1_point()
    if point['pn_kws'] != NORMS['fitted']:
        raise RuntimeError(f"the fitted model's normalization is {point['pn_kws']}, not the lock's")
    P, _ = load_pieces(lock)
    choice = _read_json(out_dir() / 'step1_score.json')['step2_choice']
    fits = P[f"{choice['norm']}_{choice['rung']}_all"]['fits']
    n = 0
    for row in rows:
        if row['tag'] not in set(runs_table()['tag'].astype(str)):
            n += run_read(row, lane, lock, choice, fits, point, reclaim) is not None
    print(f'{LABEL} lane {lane}: {n} reads run of {len(rows)} allowed', flush=True)
    return n


def loader(arm: str, lock: Mapping):
    """E136's loader of an arm's reads; the mixture panel's are not loaded while the lock's setting is off."""
    from kcq import stage_readings as R

    def load(pt, claw_after: bool = False):
        if pt.panel == MIXTURES and not mixtures_allowed(lock):
            return None
        try:
            return R.load_step3_run(tag_of(arm, pt.panel, pt.wiring), dirs=read_dirs())
        except FileNotFoundError:
            return None
    return load


def megamat_errors(F, names: Mapping[str, str], wirings: Sequence[str], half: str) -> Dict[str, dict]:
    """Per arm and wiring its megamat stage error ('stage') and each stage's (E136's `score_megamat`, strength by odor),
    against a half of the flies; an arm with a read missing is left out."""
    out = {}
    for arm, name in names.items():
        sc = F.score_megamat(name, F.LOSS_STAGES, half, list(wirings))
        if sc is not None:
            out[arm] = F.megamat_values(sc, F.LOSS_STAGES, list(wirings))
    return out


def megamat_changes(vals: Mapping[str, Mapping], arm: str, wirings: Sequence[str], against: str = BASE
                    ) -> Dict[str, Optional[dict]]:
    a, b = vals.get(arm), vals.get(against)
    return {s: None if a is None or b is None else changes_of({w: v[s] for w, v in a.items()},
                                                             {w: v[s] for w, v in b.items()}, wirings)
            for s in ('stage', *STAGES)}


def score_reads(F, names: Mapping[str, str], arm: str, lock: Mapping) -> dict:
    """Steps 2 and 3 on the saved reads, inside E136's module with the arms registered under `names`: step 2's gate
    against the held-out half (of record) and the fit half, with the permuted table beside; for a candidate, T, the
    held-out panels, the bands and "holds"."""
    from experiments.E67_apl_effect_fits import full_row
    from kcq import stage_readings as R
    step2 = {}
    for half in ('held', 'fit'):
        v = megamat_errors(F, names, STEP2_WIRINGS, half)
        ch = megamat_changes(v, arm, STEP2_WIRINGS)
        step2[half] = dict(values=v, changes=ch, gate=megamat_gate(ch['stage'], ch, lock['stage_spreads']),
                           permuted=megamat_changes(v, arm + PERM_SUFFIX, STEP2_WIRINGS)['stage'],
                           against_permuted=megamat_changes(v, arm, STEP2_WIRINGS, arm + PERM_SUFFIX)['stage'])
    cand = step2['held']['gate']['passes']
    rec = dict(step2=dict(candidate=cand, of_record='held', **step2))
    if not cand:
        return rec
    v = megamat_errors(F, names, T_WIRINGS, 'held')
    ch = megamat_changes(v, arm, T_WIRINGS)
    on_t = megamat_gate(ch['stage'], ch, lock['stage_spreads'])
    pv, bands = {}, {}
    for x in (BASE, arm):
        rows = F.score_panels(names[x], wirings=list(ALL_WIRINGS))
        pv[x] = F.panel_values(rows, names[x]) if len(rows) else {}
        for w in ALL_WIRINGS:
            run = F.load_read(F.ReadPoint(names[x], 'apl16', w, None))
            if run is not None:
                o = {c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in R.CONDITIONS}
                bands.setdefault(x, {})[w] = dict(full_row(o), **F.apl16_realism(o['on'][0], o['off'][0]))
    pc = {'/'.join(k): changes_of(pv[arm].get(k, {}), pv[BASE].get(k, {}), ALL_WIRINGS) for k in PANEL_KEYS}
    verdict = holds_verdict(on_t, pc, lock['panel_spreads'], bands_left(bands.get(arm, {}), bands.get(BASE, {})),
                            mixtures_allowed(lock))
    rec['step3'] = dict(holds=verdict['holds'], verdict=verdict, on_T=on_t, T_values=v, T_changes=ch, panels=pc,
                        apl16=bands, concentrations=H.APPROX_CONC_NOTE,
                        control_mixtures_in_megamats_units=mixture_units_beside(F, names, arm, lock))
    return rec


def part_score() -> dict:
    """The outcome and what it rests on: step 0 and step 1's records, and, for a kept rung, `score_reads` (E136's score
    functions under the strength measure)."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock = require_ready('score')
    core = lock_core_sha(lock)
    s0, s1 = (_read_json(out_dir() / f) for f in ('step0.json', 'step1_score.json'))
    s0, s1 = (x if x is not None and x.get('lock_core_sha256') == core else None for x in (s0, s1))
    ident = None if s0 is None else bool(s0['identities']['ok'])
    choice = (s1 or {}).get('step2_choice')
    rec: dict = dict(identity_ok=ident, any_kept=None if s1 is None else s1['any_kept'], step2_choice=choice)
    if ident and choice:
        a = arm_name(choice)
        names = {x: f'{LABEL}:{x}' for x in (BASE, a, a + PERM_SUFFIX)}
        with E139.e136() as F, F.paths(out=local_dir('score')):
            try:
                for x, nm in names.items():
                    F.register_variant(nm, loader(x, lock))
                rec.update(score_reads(F, names, a, lock))
            finally:
                for nm in names.values():
                    F.VARIANT_LOADERS.pop(nm, None)
    rec['outcome'] = outcome_letter(ident, rec['any_kept'], (rec.get('step2') or {}).get('candidate'),
                                    (rec.get('step3') or {}).get('holds'))
    order = (s1 or {}).get('order') or {}
    rec['beside_e'] = dict(
        order_found={n: v['value']['found'] for n, v in order.items()},
        n_extremes_testable={n: v['value']['n_testable'] for n, v in order.items()},
        published_order={n: v['value'] for n, v in ((s1 or {}).get('published_order') or {}).items()},
        terminals_differ=None if s0 is None else s0['terminals']['terminals, without its own']['differs'])
    rec['to_name'] = dict(kept_rules_differ=(s1 or {}).get('rules_differ'), rung_h=(s1 or {}).get('rung_h'),
                          crosses_normalizations=None if not choice else choice['crosses_normalizations'],
                          mixtures_setting='on' if mixtures_allowed(lock) else 'off')
    rec.update(run_record(lock, t0))
    _write_json(out_dir() / 'score.json', rec)
    _provenance('score', run_record(lock, t0))
    print(f"{LABEL}: outcome {rec['outcome']}; beside (e) {rec['beside_e']}; to name {rec['to_name']}", flush=True)
    return rec


def bands_left(arm: Mapping[str, Mapping], base: Mapping[str, Mapping]) -> Optional[List[str]]:
    """The wirings on which the arm has a realism flag and the base has none; None while a wiring is unread."""
    if any(w not in arm or w not in base for w in ALL_WIRINGS):
        return None

    def flag(r):
        return isinstance(r.get('realism_flag'), str) and r['realism_flag'] not in ('', 'nan', 'None')
    return [w for w in ALL_WIRINGS if flag(arm[w]) and not flag(base[w])]


def mixture_units_beside(F, names: Mapping[str, str], arm: str, lock: Mapping) -> Optional[dict]:
    """Beside the reading of record (as uploaded): the control mixtures in megamat's units, by E203's reader, the arm
    against the base on the eight wirings. None while the lock's setting is off or a read is missing."""
    if not mixtures_allowed(lock):
        return None
    from experiments import E203_guard_readings as E203
    err = {}
    for x in (BASE, arm):
        runs = {w: F.load_read(F.ReadPoint(names[x], MIXTURES, w, None)) for w in ALL_WIRINGS}
        if any(r is None for r in runs.values()):
            return None
        err[x] = E203.errors_of(E203.reading_pops(runs, E203.READING_MEGAMAT), E203.reading_ref(E203.READING_MEGAMAT))
    return dict(reading=E203.READING_MEGAMAT, errors=err, change=changes_of(err[arm], err[BASE], ALL_WIRINGS),
                spread_of_base=E203.spread_of(err[BASE]))


def part_variants() -> pd.DataFrame:
    """variants.csv for the model-output archive: one row per saved read with its table and the absolute parameters of
    both conditions."""
    r = runs_table()
    keep = [c for c in ('norm', 'rung', 'pn_inhadd', 'pn_inhsc', *AL.VARIANT_COLUMNS, 'table_sha256') if c in r]
    df = pd.DataFrame([dict(tag=x['tag'], variant=x['tag'], part='reads', subdir='reads', panel=x['panel'], arm=x['arm'],
                            wiring=x['wiring'], model=AL.FAMILY,
                            kind=f"the fitted model on wiring {x['wiring']}, {x['panel']} input, both response rates held: "
                                 + ('no table' if x['arm'] == BASE else f"PN rates of rung {x['arm']} on 28 glomeruli"),
                            **{c: x[c] for c in keep}) for x in r.to_dict('records')])
    _write_csv(out_dir() / 'variants.csv', df)
    print(f'{LABEL}: {len(df)} variants', flush=True)
    return df


PARTS: Tuple[str, ...] = ('lock', 'copy-lock', 'step0', 'step1', 'step1-score', 'diagnostics', 'list', 'read', 'score',
                          'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--lane', default=None, help="'<host>-<n>', for --part step1 and read")
    ap.add_argument('--pieces', nargs='*', default=None, help="--part step1: only the pieces whose name holds one of these "
                                                              "(e.g. fitted_S, perm)")
    ap.add_argument('--tags', nargs='*', default=None, help='--part read: only these reads')
    ap.add_argument('--reclaim', action='store_true', help="take claims whose lane has died (never a running one's)")
    ap.add_argument('--dry', action='store_true', help='--part step0: no olfsysm build and nothing in the shared directory')
    a = ap.parse_args(argv)
    if a.part in ('step1', 'read') and not a.lane:
        ap.error(f'--part {a.part} needs --lane')
    if a.dry and a.part != 'step0':
        ap.error("--dry is step 0's")
    if a.part == 'lock':
        write_lock()
    elif a.part == 'copy-lock':
        print(f'{out_dir() / LOCK_NAME}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0(a.dry)
    elif a.part == 'step1':
        part_step1(a.lane, a.pieces, a.reclaim)
    elif a.part == 'read':
        part_read(a.lane, a.tags, a.reclaim)
    else:
        {'step1-score': part_step1_score, 'diagnostics': part_diagnostics, 'list': part_list, 'score': part_score,
         'variants': part_variants}[a.part]()


if __name__ == '__main__':
    main()

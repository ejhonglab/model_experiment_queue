#!/usr/bin/env python3
"""E185, APL as glomerulus channels mixed by a measured pair matrix (experiment_priorities.md E185; the shared
directory's notes/new_directions_2026-12-14.md, entry E185, planned by a Fable subagent, claude-fable-5-2, spawned from
atlas 2026-12-14 11:28; approved by Tom 2026-12-14 about 11:20). Reads at fixed values named beforehand; no fit, no
search, no olfsysm change.

The units (UNITS in the lock): one APL unit per glomerulus with boutons in the hemibrain's calyx (the hemibrain
wiring's boutons, as the family's saved megamat run on 'real' names them). Each bouton and each claw is inhibited by its
own glomerulus's unit (APL->bouton and APL->claw shares one-hot); its drive to APL is spread over the units by its
glomerulus's row of the mixing matrix (1 - beta) x equal shares + beta x a row-normalized pair matrix (bouton->APL and
claw->APL shares). At beta = 0 every unit has the single APL's potential. No coupling between units.

The builder check (design item 1, `builder_check`): olfsysm already takes the four tables separately (olfsysm.cpp
`check_apl_units` and the `apl_units` branches of `sim_KC_layer`: wAPLKC_units and wAPLPN_units from the units,
wKCAPL_units and wPNAPL_units to them, each row a claw's or bouton's shares summing to 1), so the tables are built in
Python, as E162 built its 529 arbor units, and set on the family's olfsysm variables (`set_units`) after the family's
single-APL build with its four weights (E183's `build_with`, base F). pyolfsysm's fixed-parameter simulator sets
neither the tables nor the coupling when built without `apl_unit_coupling`, so they hold through every simulation.

The pair matrices (in the lock, `lock_contents`; reads take them from it):
- 'own': the identity;
- 'coact': the positive part of the Pearson correlation of two glomeruli's ORN responses over the 27 stimuli megamat's
  read leaves out (E183 step 0's `on_hand_orn` and `left_out`, E161's odors on hand), 1 on the diagonal;
- 'prox': the cosine of two glomeruli's bouton territories over the hemibrain's 529 APL arbor units (E183 step 0's
  `glomerulus_territories`: each glomerulus's share of its boutons' APL<->PN synapses in each unit, both directions);
- 'coactperm1', 'coactperm2': 'coact' with the labels of the units with ORN data permuted (rows and columns together),
  two draws (PERM_SEEDS).
A unit without data for a matrix pairs only with itself in it.

Arms (ARMS): the three matrices at beta 0.25, 0.5 and 1 and the two permuted draws at 0.5, megamat on T's four wirings
(44 reads), each read from the family's saved megamat run with both response rates held again at its own counts
(E161's `hold_arm`, E139's form, as E183's reads). Part I: beta = 0 ('ch-equal-b0') on P3 returns that saved run with 0
differing counts and both hold factors 1.

Parts (CLI `--part`):
- check: the builder check (builder_check.json; no simulation);
- lock: experiments/E185_lock.json and results/.../lock.json, byte-identical; commit it before any read;
- identity: part I on P3 (identity_P3.json);
- read: `--lane <host>-<n> [--arms ...] [--wirings ...] [--reverse] [--max-rss-gb G]`, claims as E183's;
- score: E183's classes on T against the held-out half, 'specific' against the permuted draws (score_arms.csv,
  score.json);
- list: every planned read with its state;
- variants (no simulation): variants.csv for the model-output archive's params.csv, one row per archived read.

Outputs: results/E185_glomerulus_apl_channels/ (lock.json, builder_check.json, identity_P3.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, unit_potentials/<tag>.parquet, score_*.csv,
score.json); runs in outputs/E185_glomerulus_apl_channels/read/ and the archive's data/model_outputs/E185.../read/ (E134's
step-3 layout, with <tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E185_glomerulus_apl_channels --part check
    ./venv/bin/python -u -m experiments.E185_glomerulus_apl_channels --part lock      # then commit E185_lock.json
    OMP_NUM_THREADS=6 OMP_THREAD_LIMIT=6 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E185_glomerulus_apl_channels --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E185_glomerulus_apl_channels --part read --lane <host>-<n> [--reverse] [--max-rss-gb 20]
    ./venv/bin/python -u -m experiments.E185_glomerulus_apl_channels --part score
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import socket
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import sparse

from kcq import harness as H
from kcq import apl_units as AU

EXPERIMENT = 'E185_glomerulus_apl_channels'
SCRIPT = 'experiments/E185_glomerulus_apl_channels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E185_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28'
SPEC_NOTE = 'notes/new_directions_2026-12-14.md'
ENTRY = ("experiment_priorities.md item E185 (" + SPEC_NOTE + ", entry E185; planned by " + PLANNER
         + "; approved by Tom 2026-12-14 about 11:20)")
CANONICAL_NAME = 'APL as glomerulus channels mixed by a measured pair matrix'
PANEL = 'megamat'
BASE = 'F'
UNITS_WIRING = 'real'
IDENTITY_WIRING = 'P3'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 20.0
N_LEFT_OUT = 27
N_ARBOR_UNITS = 529
PERM_SEEDS: Dict[str, int] = {'coactperm1': 18501, 'coactperm2': 18502}
MATRICES: Tuple[str, ...] = ('own', 'coact', 'prox', 'coactperm1', 'coactperm2')
BETAS: Tuple[float, ...] = (0.25, 0.5, 1.0)
# the potentials of olfsysm's units integrated again must give its mean over units (inh_sims) to this, relative
MEAN_CHECK_TOL = AU.MEAN_CHECK_TOL
# the factored drive of the claws' reader against olfsysm's own tables, relative to the largest drive
FACTORED_TOL = 1e-12


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: 'ch-<matrix>-b<100 x beta>' (ASCII, no '_').
        matrix: a MATRICES key.
        beta: the weight of the row-normalized pair matrix in the mixing.
        role: 'test', 'control' (the permuted draws) or 'identity' (beta 0, part I).
        control: the arms its 'specific' class is read against.
        description: in plain words.
    """
    name: str
    matrix: str
    beta: float
    role: str = 'test'
    control: Tuple[str, ...] = ()
    description: str = ''


def arm_name(matrix: str, beta: float) -> str:
    return f'ch-{matrix}-b{int(round(100 * beta))}'


_CONTROLS = (arm_name('coactperm1', 0.5), arm_name('coactperm2', 0.5))
_WORDS = {'own': "its own glomerulus's unit", 'coact': 'the units of the glomeruli active with it across other odors',
          'prox': 'the units of the glomeruli whose bouton territories lie near'}


def _test(matrix: str, beta: float) -> ArmSpec:
    return ArmSpec(arm_name(matrix, beta), matrix, beta, 'test', _CONTROLS,
                   f'each claw and bouton drives {_WORDS[matrix]} with weight {beta:g} (the rest equally)')


# step 1's order: the middle beta and its first control, then beta 1, then 0.25, then the second control
_ARMS: List[ArmSpec] = [
    _test('own', 0.5), _test('coact', 0.5), _test('prox', 0.5),
    ArmSpec(_CONTROLS[0], 'coactperm1', 0.5, 'control', (), 'co-activity at 0.5, labels permuted (draw 1)'),
    _test('own', 1.0), _test('coact', 1.0), _test('prox', 1.0),
    _test('own', 0.25), _test('coact', 0.25), _test('prox', 0.25),
    ArmSpec(_CONTROLS[1], 'coactperm2', 0.5, 'control', (), 'co-activity at 0.5, labels permuted (draw 2)'),
]
ARMS: Dict[str, ArmSpec] = {a.name: a for a in _ARMS}
STEP1: Tuple[str, ...] = tuple(a.name for a in _ARMS)
IDENTITY_ARM = ArmSpec('ch-equal-b0', 'own', 0.0, 'identity', (), 'beta 0: every unit the single APL')

OUTCOMES: Dict[str, str] = {
    'z': 'The builder needs an olfsysm change (1 in 10). It stops for Yang\'s or Tom\'s word.',
    'a': 'A scheme improves megamat at no cost and holds on the panels (1 in 10).',
    'b': 'One moves the co-response toward the flies at a cost (1 in 5).',
    'c': ('Nothing moves (3 in 5): glomerulus-combination dependence through APL is closed in the forms that anatomy '
          'and co-activity give.'),
}
# where the entry is silent and this code chose
STATEMENTS: Tuple[str, ...] = (
    "The units: the glomeruli of the hemibrain wiring's boutons (the family's saved megamat run on 'real', its "
    "units metadata), in sorted order; every claw's and bouton's glomerulus on each wiring read must be one of them "
    "(a read refuses otherwise).",
    "The build: the family's single-APL build with base F's four weights (E183's `build_with`), olfsysm's unit tables "
    "then set on its variables with n_apl_units and a zero coupling matrix (`set_units`); with APL off the units "
    "inhibit nothing, so every read checks that its threshold factor is 1 and its APL-off run is the family's, count "
    "for count (E162's check).",
    "Co-activity: the Pearson correlation of the lab's ORN input over the 27 stimuli on hand that megamat's read leaves "
    "out (E183 step 0's `on_hand_orn` and `left_out`), its positive part, 1 on the diagonal; a unit without ORN data, "
    "or without variance over those stimuli, pairs only with itself.",
    "Proximity: the cosine of the glomeruli's territories over the 529 arbor units (E183 step 0's "
    "`glomerulus_territories`, both directions of the APL<->PN synapses, calyx, APL_R); a unit without a territory "
    "pairs only with itself.",
    "Row normalization: each row of the pair matrix over its sum, the diagonal's 1 included, so that beta 1 with "
    "'own' sends each glomerulus's drive to its own unit alone.",
    "The permuted draws: co-activity's labels permuted among the units with ORN data (unit g takes the row and column "
    "of unit pi(g)), numpy's default_rng(18501) and (18502); the units without ORN data keep their own channel.",
    "'Specific': every test arm against both permuted draws (the only controls, read at beta 0.5), E183's rule "
    "(`specific_of`); for the arms at beta 0.25 and 1 the comparison is across beta and the score marks it "
    "('control_beta').",
    "The claws are read with each claw's own unit's inhibition (kcq.apl_units' reader and its check of the units' "
    "potentials against olfsysm's mean at every odor), the units' drive factored as the mixing matrix times the "
    "glomeruli's summed drive (`ChannelClawReader`), checked against olfsysm's tables at every run.",
    "The score: E183's classes and pure functions (`strength_classes`, `co_classes`, `specific_of`) against the "
    "unrefitted family on T against the held-out half; megamat's stage error the mean over T's wirings.",
    "Realism: step 1 reads megamat only, which carries no band; the four bands apply to step 2's APL16 reads.",
)
OPEN_POINTS: Tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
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


def rss_gb() -> float:
    """This process's resident memory now (GB, /proc/self/status's VmRSS)."""
    try:
        for line in Path('/proc/self/status').read_text().splitlines():
            if line.startswith('VmRSS:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('nan')


def _peak_rss_gb() -> float:
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _e171():
    from experiments import E171_oracle_coresponders_stages as E171
    return E171


def _e183():
    from experiments import E183_glomerulus_apl_screen as E183
    return E183


def _step0():
    from analyses import E183_step0 as S0
    return S0


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


# ---------------------------------------------------------------------------
# names

def spec_of(arm: str) -> ArmSpec:
    if arm == IDENTITY_ARM.name:
        return IDENTITY_ARM
    return ARMS[arm]


def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'ch-coact-b50_megamat_P3'."""
    spec_of(arm)
    if panel != PANEL:
        raise ValueError(f'{panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, wiring, panel)
    return arm, panel, wiring


def planned_reads(arms: Optional[Sequence[str]] = None, wirings: Optional[Sequence[str]] = None
                  ) -> List[Tuple[str, str]]:
    """(arm, wiring) of step 1's reads in a forward lane's order: per arm in STEP1's order, per wiring of T."""
    order = STEP1
    if arms is not None:
        bad = [a for a in arms if a not in order]
        if bad:
            raise ValueError(f'arms not in step 1: {bad}')
        order = tuple(a for a in order if a in set(arms))
    if wirings is None:
        from experiments import E136_stage_population_fit as F
        wirings = F.T_WIRINGS
    return [(a, w) for a in order for w in wirings]


# ---------------------------------------------------------------------------
# the matrices (pure; the tests plant them)

def positive_pairs(sim: Optional[pd.DataFrame], units: Sequence[str]) -> pd.DataFrame:
    """units x units: the positive part of the similarity `sim` (glomeruli x glomeruli) on the units, 1 on the
    diagonal; a unit missing from `sim`, or with NaN there, has 0 in its place (so a unit without data pairs only
    with itself)."""
    u = [str(x) for x in units]
    if sim is None:
        P = np.zeros((len(u), len(u)))
    else:
        s = sim.copy()
        s.index, s.columns = s.index.astype(str), s.columns.astype(str)
        P = s.reindex(index=u, columns=u).to_numpy(dtype=float)
        P = np.where(np.isfinite(P), np.maximum(P, 0.0), 0.0)
    np.fill_diagonal(P, 1.0)
    if not np.allclose(P, P.T, rtol=0, atol=1e-12):
        raise ValueError('the pair matrix is not symmetric')
    return pd.DataFrame(P, index=pd.Index(u, name='glomerulus'), columns=pd.Index(u, name='glomerulus'))


def identity_pairs(units: Sequence[str]) -> pd.DataFrame:
    return positive_pairs(None, units)


def with_data(sim: pd.DataFrame, units: Sequence[str]) -> List[str]:
    """The units with a finite off-diagonal similarity in `sim` (for co-activity: ORN data with variance), in the
    units' order."""
    s = sim.copy()
    s.index, s.columns = s.index.astype(str), s.columns.astype(str)
    out = []
    for g in units:
        g = str(g)
        if g not in s.index:
            continue
        row = s.loc[g].drop(g, errors='ignore').reindex([str(x) for x in units if str(x) != g])
        if np.isfinite(row.to_numpy(dtype=float)).any():
            out.append(g)
    return out


def permute_labels(P: pd.DataFrame, among: Sequence[str], seed: int) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """`P` with the labels of the units `among` permuted (rows and columns together: unit g takes P's row and column
    of unit pi(g)), pi by numpy's default_rng(seed); the other units keep theirs. Returns (matrix, pi as a dict)."""
    a = [str(x) for x in among]
    perm = np.random.default_rng(int(seed)).permutation(len(a))
    pi = {a[i]: a[int(perm[i])] for i in range(len(a))}
    lab = [pi.get(str(u), str(u)) for u in P.index]
    Q = P.loc[lab, lab].copy()
    Q.index, Q.columns = P.index.copy(), P.columns.copy()
    return Q, pi


def row_normalized(P: pd.DataFrame) -> pd.DataFrame:
    """Each row of `P` over its sum (ValueError for a row summing to 0 or a negative entry)."""
    X = P.to_numpy(dtype=float)
    if (X < 0).any():
        raise ValueError('a pair matrix has a negative entry')
    s = X.sum(axis=1)
    if not (s > 0).all():
        raise ValueError('a row of the pair matrix sums to 0')
    return pd.DataFrame(X / s[:, None], index=P.index, columns=P.columns)


def mixing(pair: pd.DataFrame, beta: float) -> pd.DataFrame:
    """(1 - beta) x equal shares + beta x `pair` row-normalized: units x units, each row a glomerulus's shares of its
    drive to the units (summing to 1). At beta 0 every share is exactly 1 / n."""
    b = float(beta)
    if not 0.0 <= b <= 1.0:
        raise ValueError(f'{beta=}')
    n = pair.shape[0]
    eq = np.full((n, n), 1.0 / n)
    X = (1.0 - b) * eq + b * row_normalized(pair).to_numpy(dtype=float)
    return pd.DataFrame(X, index=pair.index, columns=pair.columns)


def unit_index(units: Sequence[str], glomeruli: Sequence, what: str) -> np.ndarray:
    """Each of `glomeruli`'s unit (its position in `units`); ValueError naming those that are not units."""
    idx = {str(u): i for i, u in enumerate(units)}
    g = [str(x) for x in glomeruli]
    bad = sorted(set(x for x in g if x not in idx))
    if bad:
        raise ValueError(f'{what} of glomeruli that are not units: {bad}')
    return np.asarray([idx[x] for x in g], dtype=np.int64)


def channel_tables(W: pd.DataFrame, units: Sequence[str], mix: pd.DataFrame, name: str) -> AU.UnitTables:
    """olfsysm's unit tables (kcq.apl_units.UnitTables) for a claw x bouton wiring `W` (one bouton per claw): from the
    units (APL->claw, APL->bouton) each claw's and bouton's own glomerulus's unit; to the units (claw->APL,
    bouton->APL) its glomerulus's row of `mix`."""
    from experiments import E75_glomerulus_apl_profile as E75
    u = [str(x) for x in units]
    Mx = mix.reindex(index=u, columns=u).to_numpy(dtype=float)
    if not np.isfinite(Mx).all():
        raise ValueError('the mixing matrix is not over the units')
    ci = unit_index(u, E75.claw_glomeruli(W).to_numpy(), 'claws')
    bi = unit_index(u, W.columns.get_level_values('glomerulus'), 'boutons')
    n = len(u)

    def onehot(rows: np.ndarray) -> sparse.csr_matrix:
        return sparse.csr_matrix((np.ones(len(rows)), (np.arange(len(rows)), rows)), shape=(len(rows), n))
    t = AU.UnitTables(name=name, apl_kc=onehot(ci), kc_apl=sparse.csr_matrix(Mx[ci]), apl_pn=onehot(bi),
                      pn_apl=sparse.csr_matrix(Mx[bi]))
    AU.check_tables(t, W.shape[0], W.shape[1])
    return t


def unit_drive(tables: AU.UnitTables, claw_drive: np.ndarray, bouton_drive: np.ndarray) -> np.ndarray:
    """Each unit's input as olfsysm forms it (before the factor of the number of units): its claw->APL shares of the
    claws' weighted drive plus its bouton->APL shares of the boutons'."""
    return (tables.kc_apl.T @ np.asarray(claw_drive, dtype=float)
            + tables.pn_apl.T @ np.asarray(bouton_drive, dtype=float))


# ---------------------------------------------------------------------------
# the sources (the lock computes the matrices once; reads take them from the lock)

def units_from_run() -> Tuple[List[str], dict]:
    """The units: the glomeruli of the hemibrain wiring's boutons, from the family's saved megamat run on 'real'
    (its units metadata, E134's `bouton_glomerulus`), sorted; with a record."""
    E161 = _e161()
    _, run = E161.start_point(UNITS_WIRING, PANEL)
    bg = [str(x) for x in np.asarray(run.meta['bouton_glomerulus'])]
    units = sorted(set(bg))
    return units, dict(run=run.tag, source=run.source, n_boutons=len(bg), n_units=len(units))


def coactivity_source() -> Tuple[pd.DataFrame, dict]:
    """The co-activity's similarity (glomeruli x glomeruli, Pearson over the stimuli megamat's read leaves out) and a
    record (the stimuli, the input's sha256)."""
    S0 = _step0()
    from experiments.E77_input_screen import frame_sha256
    orn, st = S0.on_hand_orn()
    keep = S0.left_out(st, PANEL)
    if len(keep) != N_LEFT_OUT:
        raise RuntimeError(f'{len(keep)} stimuli left out by megamat, the entry says {N_LEFT_OUT}')
    X = orn[keep]
    return S0.coactivity(X), dict(stimuli=list(keep), n_stimuli=len(keep), n_glomeruli=int(X.shape[0]),
                                  input_sha256=frame_sha256(X))


def proximity_source() -> Tuple[pd.DataFrame, dict]:
    """The proximity's similarity (the cosine of the glomeruli's territories over the arbor units) and a record."""
    S0 = _step0()
    shares, rec = S0.glomerulus_territories()
    if int(rec['n_units']) != N_ARBOR_UNITS:
        raise RuntimeError(f"{rec['n_units']} arbor units, the entry says {N_ARBOR_UNITS}")
    return S0.cosine_similarity(shares), dict(rec, shares_sha256=_sha(shares.to_numpy()))


def pair_matrices(units: Sequence[str], coact_sim: pd.DataFrame, prox_sim: pd.DataFrame
                  ) -> Tuple[Dict[str, pd.DataFrame], dict]:
    """The five pair matrices (MATRICES) over the units, and a record (the units each has data for, the draws)."""
    co = positive_pairs(coact_sim, units)
    among = with_data(coact_sim, units)
    out = {'own': identity_pairs(units), 'coact': co, 'prox': positive_pairs(prox_sim, units)}
    rec = dict(coact_units=among, prox_units=with_data(prox_sim, units), permutations={})
    for name, seed in PERM_SEEDS.items():
        out[name], pi = permute_labels(co, among, seed)
        rec['permutations'][name] = dict(seed=seed, among='coact_units', pi=pi)
    return out, rec


def matrix_record(P: pd.DataFrame) -> dict:
    return dict(units=[str(x) for x in P.index], values=P.to_numpy(dtype=float).tolist(), sha256=_sha(P.to_numpy()),
                n_pairs=int(((P.to_numpy() > 0) & ~np.eye(len(P), dtype=bool)).sum() // 2))


def matrix_from_lock(lock: Mapping, name: str) -> pd.DataFrame:
    """A pair matrix as the lock holds it; RuntimeError if its values are not its sha256."""
    r = lock['matrices'][name]
    u = pd.Index(r['units'], name='glomerulus')
    P = pd.DataFrame(np.asarray(r['values'], dtype=float), index=u, columns=u.copy())
    if _sha(P.to_numpy()) != r['sha256']:
        raise RuntimeError(f"the lock's matrix {name} is not its sha256")
    return P


def arm_mixing(arm: str, lock: Mapping) -> pd.DataFrame:
    s = spec_of(arm)
    return mixing(matrix_from_lock(lock, s.matrix), s.beta)


# ---------------------------------------------------------------------------
# the builder check

def builder_check(write: bool = True) -> dict:
    """Design item 1: can olfsysm take separate tables to and from the units, built in Python? Answered from the code
    (file and line evidence) with no simulation; written to builder_check.json."""
    import inspect
    from pyolfsysm import mb_model as M
    osd = Path(M.__file__).resolve().parents[1]
    cpp = osd / 'libolfsysm' / 'src' / 'olfsysm.cpp'
    text = cpp.read_text().splitlines()

    def lines_of(*needles: str) -> Dict[str, List[int]]:
        return {n: [i + 1 for i, s in enumerate(text) if n in s] for n in needles}
    ev = lines_of('void check_apl_units', 'rv.kc.wAPLKC_units * inh.col(t-1)', 'rv.pn.wAPLPN_units * inh.col(t-1)',
                  'rv.kc.wKCAPL_units * claw_apl_input', 'rv.pn.wPNAPL_units * bouton_apl_input',
                  'double(p.kc.n_apl_units) * apl_drive_units', 'check(p.kc.wPNKC_one_row_per_claw)')
    src = inspect.getsource(M.make_fixed_param_kc_simulator)
    rec = dict(
        answer=('yes, with no olfsysm change: olfsysm takes the four tables separately (from the units: wAPLKC_units '
                'claws x units and wAPLPN_units boutons x units; to the units: wKCAPL_units units x claws and '
                'wPNAPL_units units x boutons), checks only that each claw\'s and bouton\'s shares are non-negative '
                'and sum to 1 (or 0) and that the coupling is symmetric, non-negative and 0 on its diagonal, and '
                'scales each unit\'s input by the number of units; the tables are built in Python and set on the '
                'family\'s variables, as E162 set its 529 arbor units (kcq.apl_units.set_tables)'),
        evidence=dict(olfsysm_cpp=str(cpp), lines=ev,
                      simulator_sets_units_only_with_apl_unit_coupling=('apl_unit_coupling is not None' in src
                                                                        and 'rv.kc.apl_unit_coupling' in src)),
        olfsysm_build=getattr(__import__('olfsysm'), 'build_info', lambda: None)(),
        host=_host(), time=_now(), **_commits())
    if write:
        _write_json(out_dir() / 'builder_check.json', rec)
    return rec


# ---------------------------------------------------------------------------
# the model of a read

def _cell_value(cells: Mapping, name: str):
    """A closure cell's value; None where the closure has no such cell or the cell was never assigned."""
    c = cells.get(name)
    if c is None:
        return None
    try:
        return c.cell_contents
    except ValueError:
        return None


def set_units(built, tables: AU.UnitTables) -> dict:
    """Sets the unit tables on a built single-APL model's olfsysm variables (n_apl_units, the four tables, a zero
    coupling), after checking that its simulator was built without pyolfsysm's units and that every claw and bouton
    with an APL weight has shares (kcq.apl_units' `support`). Returns the build's record."""
    mp, rv, _ = built.vars()
    if int(mp.kc.n_apl_units) != 1 or 'apl_unit_coupling' in (built.info.get('kws') or {}):
        raise RuntimeError('the model is already split into units')
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    if _cell_value(cells, 'apl_unit_coupling') is not None or 'apl_unit_coupling' in built.params:
        raise RuntimeError("the simulator sets pyolfsysm's own units' coupling at every simulation")
    weights = {k: np.asarray(cells[f'{k}_unscaled'].cell_contents, dtype=float).ravel() for k in AU.WEIGHTS}
    sup = AU.support(tables, weights)
    AU.check_support(sup)
    AU.set_tables(mp, rv, tables)
    rv.kc.apl_unit_coupling = sparse.csc_matrix((tables.n_units, tables.n_units))
    return dict(tables=tables.name, tables_sha256=tables.digest(), n_units=int(tables.n_units), support=sup,
                coupling='none (a zero matrix)')


class _Factored:
    """A to-the-units table (units x rows) factored as the mixing matrix's transpose times the rows' glomerulus
    membership: `T @ v` is mix.T @ (v summed by unit)."""

    def __init__(self, mix: np.ndarray, rows_unit: np.ndarray):
        self.mixT = np.ascontiguousarray(np.asarray(mix, dtype=float).T)
        self.rows_unit = np.asarray(rows_unit, dtype=np.int64)
        self.n = int(self.mixT.shape[0])

    def __matmul__(self, v):
        return self.mixT @ np.bincount(self.rows_unit, weights=np.asarray(v, dtype=float), minlength=self.n)


class ChannelClawReader(AU.UnitsClawReader):
    """kcq.apl_units' `UnitsClawReader` with the units' drive factored (`_Factored`), checked at each run against
    olfsysm's own to-the-units tables; the units' potentials are checked against olfsysm's mean at every odor, as
    there."""

    def __init__(self, mix: np.ndarray, claw_unit: np.ndarray, bouton_unit: np.ndarray, seed: int = 0):
        self.mix = np.asarray(mix, dtype=float)
        self.claw_unit = np.asarray(claw_unit, dtype=np.int64)
        self.bouton_unit = np.asarray(bouton_unit, dtype=np.int64)
        self.seed = int(seed)
        self.checks: List[dict] = []

    def step(self, mp, rv):
        """kcq.apl_units' `_UnitStep` with the two to-the-units tables factored, after checking them on random
        drives against olfsysm's own (relative FACTORED_TOL)."""
        s = AU._UnitStep(mp, rv)
        rng = np.random.default_rng(self.seed)
        rec = {}
        for name, rows in (('Uka', self.claw_unit), ('Upa', self.bouton_unit)):
            full = getattr(s, name)
            fac = _Factored(self.mix, rows)
            v = rng.uniform(0.0, 1.0, size=full.shape[1])
            a, b = full @ v, fac @ v
            err = float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(a))), 1e-300))
            if not err <= FACTORED_TOL:
                raise RuntimeError(f'the factored {name} differs from olfsysm\'s table by {err:.3g} (relative)')
            rec[name] = err
            setattr(s, name, fac)
        self.checks.append(rec)
        return s

    def for_run(self, mp, rv, windows: Mapping[str, np.ndarray]) -> Callable:
        from pyolfsysm.mb_model import get_sim_var
        step = self.step(mp, rv)
        btn = get_sim_var(rv.pn, 'bouton_sims')
        inh_all = get_sim_var(rv.kc, 'inh_sims')
        apl_kc = sparse.csr_matrix(rv.kc.wAPLKC_units)
        rec = dict(windows=list(windows), potentials={})
        AU.RECORDS.append(rec)
        cur: dict = {}

        def odor_reader(i: int, odor: str, window: str) -> Callable:
            if cur.get('i') != i:
                u = AU.unit_potentials(mp, rv, np.asarray(btn[i]), inh_mean=np.asarray(inh_all[i]).ravel(),
                                       tol=MEAN_CHECK_TOL, step=step)
                cur.clear()
                cur.update(i=i, u=u)
                rec['potentials'][odor] = {x: u[:, idx].mean(axis=1) for x, idx in windows.items()}
            u, idx = cur['u'], windows[window]

            def reader(Wm, b, inh, wk):
                return AU.claw_inputs_units(Wm, b, u[:, idx - 1], wk, apl_kc)
            return reader
        return odor_reader


def potentials_table(records: Sequence[Mapping], units: Sequence[str]) -> pd.DataFrame:
    """The units' potentials of a read's two runs (AU.RECORDS after E134's `run_stages`: APL on, then off): rows
    (condition, window, odor), columns the units' glomeruli."""
    from kcq import stage_readings as R
    if len(records) != len(R.CONDITIONS):
        raise RuntimeError(f'{len(records)} runs of unit potentials recorded; expected {len(R.CONDITIONS)}')
    rows, idx = [], []
    for c, rec in zip(R.CONDITIONS, records):
        for o, by_w in rec['potentials'].items():
            for x, v in by_w.items():
                if len(v) != len(units):
                    raise RuntimeError(f'{len(v)} potentials for {len(units)} units')
                rows.append(np.asarray(v, dtype=float))
                idx.append((c, x, o))
    return pd.DataFrame(np.vstack(rows), index=pd.MultiIndex.from_tuples(idx, names=['condition', 'window', 'odor']),
                        columns=pd.Index([str(u) for u in units], name='glomerulus'))


def apl_off_check(hold: Mapping, start) -> dict:
    """E162's check in every read: the hold's threshold factor exactly 1 and its APL-off counts and responses the
    family's saved ones (with APL off the units inhibit nothing). RuntimeError otherwise (the builder's failure)."""
    E161 = _e161()
    resp, counts = hold['off']
    rec = dict(thr_factor=float(hold['thr_factor']),
               apl_off_spike_counts_differ=E161._differ(counts, start.conditions['off']['spike_counts']),
               apl_off_responses_differ=E161._differ(resp, start.conditions['off']['responses']))
    if rec['thr_factor'] != 1.0 or rec['apl_off_spike_counts_differ'] != 0 or rec['apl_off_responses_differ'] != 0:
        raise RuntimeError(f"the APL-off check fails (the builder's failure, not a result): {rec}")
    return rec


def hold_and_run(arm: str, wiring: str, lock: Mapping, label: str) -> dict:
    """An arm on a wiring: the family's model with base F's four weights (E183's `base_weights` and `build_with`),
    the arm's unit tables set (`channel_tables`, `set_units`), both rates held at the saved run's own response counts
    (E161's `family_counts` and `hold_arm`), the APL-off check, both conditions run with every stage saved and the
    claws read with their own unit's inhibition (`ChannelClawReader`), which must give the hold's outputs exactly."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171, E183 = _e161(), _e171(), _e183()
    t0 = time.time()
    with _family_module() as F:
        rlock = R.require_lock()
        p0, start = E171.start_of(BASE, wiring, PANEL)
        orn = B.panel_input(PANEL)
        read_targets = F.read_targets(wiring, PANEL, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    bw, W = E183.base_weights(BASE, wiring)
    built = E183.build_with(BASE, wiring, p0, bw)
    units = list(lock['units'])
    mix = arm_mixing(arm, lock)
    tables = channel_tables(W, units, mix, name=f'{arm}@{wiring}')
    build = set_units(built, tables)
    from experiments import E75_glomerulus_apl_profile as E75
    reader = ChannelClawReader(mix.to_numpy(), unit_index(units, E75.claw_glomeruli(W).to_numpy(), 'claws'),
                               unit_index(units, W.columns.get_level_values('glomerulus'), 'boutons'))
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hold['on'][0].size} entries, the saved run {size}")
    off = apl_off_check(hold, start)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    pot = potentials_table(list(AU.RECORDS), units)
    AU.RECORDS.clear()
    build['factored_checks'] = reader.checks
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets,
                built=built, start_run=start, start_params=p0, build=build, apl_off=off, potentials=pot,
                mix=mix, W=W, seconds=round(time.time() - t0, 1), peak_rss_gb=_peak_rss_gb())


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def _rel_spread(pot: np.ndarray) -> float:
    """The largest spread over units (columns) of a potentials table, relative to the row's mean (rows with a mean of
    0 left out)."""
    pot = np.asarray(pot, dtype=float)
    m = pot.mean(axis=1)
    ok = m > 0
    if not ok.any():
        return 0.0
    return float(np.max((pot[ok].max(axis=1) - pot[ok].min(axis=1)) / m[ok]))


def identity_on(wiring: str = IDENTITY_WIRING, write: bool = True) -> dict:
    """Part I: beta 0 (IDENTITY_ARM: every unit an equal share of every claw's and bouton's drive, each inhibiting its
    own glomerulus's claws and boutons) through the read's path against the family's saved megamat run on `wiring`: 0
    differing spike counts and responses with APL on and off and both hold factors 1; beside, the largest spread of the
    units' potentials as integrated again (`ChannelClawReader`), relative to their mean: olfsysm gives every unit the
    same input at beta 0, but the reader's matrix product rounds its rows apart (about 1e-16)."""
    from kcq import stage_readings as R
    E161 = _e161()
    lock = require_lock()
    t0 = time.time()
    rec = dict(wiring=wiring, arm=IDENTITY_ARM.name, host=_host(), time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), hold_form=E161.HOLD_FORM, lock_sha256=lock['sha256'],
               **_commits())
    try:
        rr = hold_and_run(IDENTITY_ARM.name, wiring, lock, label=f'E185 identity {wiring}')
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        rec.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False, seconds=round(time.time() - t0, 1))
        if write:
            _write_json(identity_path(wiring), rec)
        return rec
    start, hold, pot = rr['start_run'], rr['hold'], rr['potentials'].to_numpy(dtype=float)
    rec.update(start_run=start.tag, start_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
               thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']),
               hold_n_sims=int(hold['n_sims']),
               differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                       for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
               params_equal_start=rr['params'] == rr['start_params'],
               units_max_rel_spread=_rel_spread(pot), n_units=int(rr['build']['n_units']),
               tables_sha256=rr['build']['tables_sha256'], factored_checks=rr['build']['factored_checks'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(rec['thr_factor'] == 1.0 and rec['apl_factor'] == 1.0
                        and all(v == 0 for v in rec['differ'].values()))
    print(f"E185 identity {wiring}: exact {rec['exact']}, differ {rec['differ']}, hold x{rec['thr_factor']:.6g} / "
          f"x{rec['apl_factor']:.6g} in {rec['hold_n_sims']} simulations, units' spread {rec['units_max_rel_spread']:.2g}, "
          f"{rec['seconds']:.0f} s, peak {rec['peak_rss_gb']} GB", flush=True)
    if write:
        _write_json(identity_path(wiring), rec)
    return rec


def identity_state() -> str:
    """'exact', 'failed' or 'missing': part I (identity_P3.json)."""
    rec = _read_json(identity_path())
    if not rec or 'exact' not in rec:
        return 'missing'
    return 'exact' if rec['exact'] is True else 'failed'


# ---------------------------------------------------------------------------
# the reads

def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read_coresponse(rr: Mapping, tag: str, wiring: str) -> dict:
    """The co-response at megamat's somata of a read's run in memory (E183's reading); {'co_failed': why} if it cannot
    be read."""
    E161, E183 = _e161(), _e183()
    try:
        with _family_module() as F:
            run = F.in_memory_run(tag, rr['out'], rr['built'], dict(model='C2', wiring=wiring, panel=PANEL))
        c = E161.coresponse(run, E183.CO_READING, wiring)
        return {f'co_{k}': float(v) for k, v in c.items() if isinstance(v, (int, float, np.floating))}
    except Exception as e:   # recorded; the score reads it again from the saved run
        return dict(co_failed=f'{type(e).__name__}: {e}'[:300])


def save_read(arm: str, wiring: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_unit_potentials.parquet beside (and in
    unit_potentials/), its row in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161 = _e161()
    tag = read_tag(arm, wiring)
    spec = spec_of(arm)
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    msha = lock['matrices'][spec.matrix]['sha256']
    info = dict(model='C2', wiring=wiring, panel=PANEL, reading='read', arm=arm, base=BASE, spec=asdict(spec),
                matrix_sha256=msha, mix_sha256=_sha(rr['mix'].to_numpy()), params=p, params_off=poff,
                start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                apl_unit_build=rr['build'], apl_off=rr['apl_off'],
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                **{k: v for k, v in built.info.items() if str(k).startswith('e183_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    _put_parquet(rr['potentials'], out_dir() / 'unit_potentials' / f'{tag}.parquet')
    row = dict(tag=tag, arm=arm, matrix=spec.matrix, beta=spec.beta, role=spec.role, panel=PANEL, wiring=wiring,
               base=BASE, hold_form=E161.HOLD_FORM, n_units=int(rr['build']['n_units']),
               tables_sha256=rr['build']['tables_sha256'], matrix_sha256=msha,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    pot_on = rr['potentials'].xs('on', level='condition').to_numpy(dtype=float)
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               apl_off_spike_counts_differ=rr['apl_off']['apl_off_spike_counts_differ'],
               apl_off_responses_differ=rr['apl_off']['apl_off_responses_differ'],
               unit_potential_cv_on=float(np.nanmean(pot_on.std(axis=1) / np.where(pot_on.mean(axis=1) > 0,
                                                                                 pot_on.mean(axis=1), np.nan))),
               **read_coresponse(rr, tag, wiring),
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


def read(arm: str, wiring: str, lane: str, lock: Mapping, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed elsewhere;
    released on failure): `hold_and_run`, then `save_read`. Refused until part I is exact."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring)
    if done is not None and tag in done:
        return None
    st = identity_state()
    if st != 'exact':
        raise RuntimeError(f'{tag}: part I on {IDENTITY_WIRING} is {st}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E185 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = hold_and_run(arm, wiring, lock, label=f'E185 {tag}')
        row = save_read(arm, wiring, rr, lane, lock)
        print(f"E185 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations, co-response error {row.get('co_error', float('nan')):.3f}",
              flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, arms: Optional[Sequence[str]] = None, wirings: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB,
              log=print) -> int:
    """A lane of step 1's reads (`planned_reads`), reversed with `reverse`, skipping what is done or claimed elsewhere;
    under the committed lock (with the code's arms) and an exact part I. After a read, once the memory passes
    `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    _same_arms(lock)
    jobs = planned_reads(arms, wirings)
    n = 0
    for a, w in (jobs[::-1] if reverse else jobs):
        row = read(a, w, lane, lock, reclaim, set(reads_table().tag))
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E185 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E185 lane {lane}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every planned read of step 1 with its state (done, claimed, open)."""
    done = set(reads_table().tag)
    cdir = out_dir() / 'claims'
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rows = [dict(index=i, tag=read_tag(a, w),
                 state='done' if read_tag(a, w) in done else 'claimed' if read_tag(a, w) in claims else 'open')
            for i, (a, w) in enumerate(planned_reads())]
    df = pd.DataFrame(rows)
    log(df.to_string(index=False))
    return df


# ---------------------------------------------------------------------------
# the lock

def _arms_json() -> dict:
    return json.loads(json.dumps({a: asdict(s) for a, s in ARMS.items()}, default=_json_default))


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and step 1's order are the code's."""
    if lock.get('arms') != _arms_json() or lock.get('step1') != list(STEP1):
        raise RuntimeError("the lock's arms or step 1's order are not the code's")


def lock_contents() -> dict:
    """The definitions the lock fixes: the units, the five pair matrices with their sources and sha256, the betas, the
    arms and step 1's order, the start runs on T and P3, the hold, part I, E183's classes as read here, the outcomes,
    STATEMENTS and OPEN_POINTS."""
    from experiments import E136_stage_population_fit as F
    E161, E171, E183 = _e161(), _e171(), _e183()
    units, urec = units_from_run()
    co_sim, co_rec = coactivity_source()
    px_sim, px_rec = proximity_source()
    mats, mrec = pair_matrices(units, co_sim, px_sim)
    starts = {}
    for w in (*F.T_WIRINGS, IDENTITY_WIRING):
        _, run = E171.start_of(BASE, w, PANEL)
        off, on = E161.family_counts(run)
        starts[f'{BASE}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on)
    classes = dict(E183.CLASSES)
    classes['specific'] = ("beyond both permuted draws (co-activity at beta 0.5 with its labels permuted) by more than "
                           "the bar (strength: 0.020 on the stage error, below every draw) or the spread (the "
                           "co-response: its error below each draw's by more than 0.64 on three of four wirings, "
                           "record reading); E183's `specific_of`")
    classes.pop('stands_in', None)
    classes.pop('adds_to_the_fitted_model', None)
    e183_path = H.HERE / 'experiments' / 'E183_glomerulus_apl_screen.py'
    return dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(H.shared_dir() / SPEC_NOTE)),
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)), panel=PANEL, base=BASE,
        base_words="the unrefitted family (E171's base F) from its saved megamat run on each wiring",
        units=units, units_record=urec,
        sources=dict(coact=co_rec, prox=px_rec),
        matrices={k: matrix_record(v) for k, v in mats.items()}, matrices_record=mrec,
        betas=list(BETAS), arms=_arms_json(), step1=list(STEP1), identity_arm=asdict(IDENTITY_ARM),
        n_reads=len(planned_reads()), coupling='none (a zero matrix)', starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)",
                  apl_off_check="threshold factor 1 and the APL-off run the family's, count for count (E162's)"),
        identity=dict(wiring=IDENTITY_WIRING, arm=IDENTITY_ARM.name,
                      rule='0 differing spike counts and responses with APL on and off, both hold factors 1'),
        bars=dict(stage=E183.BAR_STAGE, stages=E183.STAGE_BARS, co_spread=E183.CO_SPREAD,
                  co_spread_matched=E183.CO_SPREAD_MATCHED, co_on=E183.CO_ON, se_times=E183.SE_TIMES),
        classes=classes, outcomes=OUTCOMES, statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        e183_runner=dict(path=str(e183_path.relative_to(H.HERE)), sha256=_sha256_file(e183_path),
                         used=['base_weights', 'build_with', 'CO_READING', 'strength_classes', 'co_classes',
                               'specific_of', 'the bars']),
        time=_now(), host=_host(), **_commits())


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E185_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only its time, host, commits,
    the E183 runner's sha256 and the spec note's."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        keep = ('time', 'host', 'spec_note', 'e183_runner', 'previous_lock_sha256')
        changed = sorted(k for k in set(old) | set(rec) if k not in keep and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), default=_json_default, sort_keys=True)
                         != json.dumps(rec.get(k), default=_json_default, sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E185_lock.json committed with no uncommitted change, unless not `check_git`, and
    the same bytes as results/.../lock.json); PermissionError otherwise. Its sha256 in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the score

def load_variant_run(pt, claw_after: bool = False):
    """A read's run for E136's score functions, None if absent or made with an arm or a matrix other than the lock's."""
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.wiring, pt.panel), dirs=read_dirs())
    except (FileNotFoundError, ValueError):
        return None
    lock = require_lock(check_git=False)
    info = run.info or {}
    spec = ARMS[pt.arm]
    if info.get('spec') != lock['arms'][pt.arm] or info.get('matrix_sha256') != lock['matrices'][spec.matrix]['sha256']:
        return None
    return run


def specific_rows(by: Mapping[str, Mapping], co: Mapping[str, Mapping]) -> Dict[str, dict]:
    """'specific' per arm (E183's `specific_of`) against the controls of its spec that are scored, with
    'controls_read' and 'control_beta' (whether the arm's beta is the controls')."""
    E183 = _e183()
    out = {}
    for a, spec in ARMS.items():
        ctl = [c for c in spec.control if by.get(c, {}).get('scored')]
        if not by.get(a, {}).get('scored') or not ctl:
            out[a] = dict(specific=None, specific_strength=None, specific_coresponse=None, controls_read='',
                          control_beta=None)
            continue
        out[a] = dict(E183.specific_of(by[a], [by[c] for c in ctl], co[a], [co[c] for c in ctl]),
                      controls_read=';'.join(ctl),
                      control_beta='same' if all(ARMS[c].beta == spec.beta for c in ctl) else 'across beta')
    return out


def part_score(log=print) -> dict:
    """E183's classes on T against the held-out half for every arm with its four reads, against the unrefitted family;
    'specific' against the permuted draws. Writes score_arms.csv and score.json."""
    from experiments import E136_stage_population_fit as F0
    E161, E183 = _e161(), _e183()
    lock = require_lock(check_git=False)
    stages = F0.LOSS_STAGES
    vals, common, level, co = {}, {}, {}, {}
    with _family_module() as F, F.paths(out=out_dir()):
        for a in ARMS:
            F.register_variant(a, load_variant_run)
        try:
            for name in [F.FAMILY, *ARMS]:
                sc = F.score_megamat(name, stages, 'held', F.T_WIRINGS)
                if sc is None:
                    continue
                vals[name] = F.megamat_values(sc, stages, F.T_WIRINGS)
                common[name] = dict(stage=float(sc['stage_error']), **{s: float(sc[f'{s}_error']) for s in stages})
                level[name] = {k: float(np.mean([vals[name][w][k] for w in F.T_WIRINGS])) for k in ('stage', *stages)}
                co[name] = {}
                for w in F.T_WIRINGS:
                    run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
                    c = E161.coresponse(run, E183.CO_READING, w)
                    co[name][w] = dict(error=float(c['error']), matched_error=float(c['matched_error']),
                                       value=float(c['value']))
                log(f"E185 score {name}: megamat stage error {level[name]['stage']:.4f} (mean over T's wirings; "
                    f"of the wirings' mean views {common[name]['stage']:.4f})")
        finally:
            for a in ARMS:
                F.VARIANT_LOADERS.pop(a, None)
        fam = F.FAMILY
    rows = []
    for a, spec in ARMS.items():
        r = dict(arm=a, matrix=spec.matrix, beta=spec.beta, role=spec.role, scored=a in common)
        if a in common and fam in common:
            r.update(stage_error=level[a]['stage'], stage_error_base=level[fam]['stage'],
                     stage_error_common=common[a]['stage'], stage_error_common_base=common[fam]['stage'],
                     **{f'{st}_error': level[a][st] for st in stages},
                     **E183.strength_classes(vals[a], vals[fam], level[a], level[fam]),
                     **E183.co_classes(co[a], co[fam]))
        rows.append(r)
    by = {r['arm']: r for r in rows}
    sp = specific_rows(by, co)
    df = pd.DataFrame([dict(r, **sp[r['arm']]) for r in rows])
    for c in ('moves_strength', 'moves_coresponse', 'costs'):
        df[c] = df[c].fillna(False).astype(bool) if c in df.columns else False
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(x, default=_json_default) if isinstance(x, (dict, list)) else x)
    _write_csv(flat, 'score_arms.csv')
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=lock['classes'], level=level,
               common=common, coresponse=co, **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'scored', 'stage_error', 'd_stage', 'se', 'stages_worse', 'co_error', 'co_error_base',
                        'n_record', 'n_matched', 'moves_strength', 'moves_coresponse', 'costs', 'specific',
                        'control_beta') if c in df.columns]
    log(df[df.scored][show].to_string(index=False))
    return res


# the reads' columns copied into variants.csv (the archive's params.csv keeps those in its PARAM_COLS)
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'n_units', 'tables_sha256', 'matrix_sha256', 'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale',
    'wPNAPL_scale', 'wKCKC_scale', 'off_fixed_thr', 'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale',
    'off_wPNAPL_scale', 'off_wKCKC_scale', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on',
    'target_off', 'thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'unit_potential_cv_on',
    'input_sha256')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its arm (matrix, beta, role), base, panel and wiring, the hold's form and the family's
    saved run it started from (the run's record), and VARIANT_READ_COLUMNS from the tag's row of the reads (the unit
    tables' and pair matrix's sha256, both conditions' absolute parameters, the rates, the hold's factors). The pair
    matrices are in the lock (results/.../lock.json). A run with no row in the reads is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        spec = d.get('spec') or {}
        r = dict(tag=tag, variant=tag, arm=d.get('arm'), matrix=spec.get('matrix'), beta=spec.get('beta'),
                 role=spec.get('role'), base=d.get('base'), panel=d.get('panel'), wiring=d.get('wiring'),
                 hold_form=d.get('hold_form'), start_run=d.get('start_run'), subdir='read', model=d.get('model'),
                 reading=d.get('reading', 'read'), coupling='none')
        r['kind_words'] = (f"{r['arm']} ({spec.get('description', '')}): APL as {row.get('n_units')} glomerulus units, "
                           f"on the {r['panel']} input, wiring {r['wiring']}, from the family's saved run "
                           f"{r['start_run']}, both response counts held at its own ({r['hold_form']}'s hold)")
        for c in VARIANT_READ_COLUMNS:
            r[c] = row.get(c) if c in row.index else None
        r.update(host=row.get('host'), lane=row.get('lane'), time=row.get('time'), lock_sha256=row.get('lock_sha256'),
                 queue_commit=row.get('queue_commit'), pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('check', 'lock', 'identity', 'read', 'score', 'list',
                                                      'variants'))
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of step 1's arms")
    ap.add_argument('--wirings', default=None, help="--part read: a comma-separated subset of T (default T's four)")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'check':
        rec = builder_check()
        print(json.dumps(rec, indent=1, default=_json_default))
    elif a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)')
    elif a.part == 'identity':
        rec = identity_on()
        if not rec.get('exact'):
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact: {rec.get('differ')} {rec.get('error')}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        ws = tuple(a.wirings.split(',')) if a.wirings else None
        part_read(a.lane, a.arms or None, ws, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.part == 'variants':
        print(f'E185 variants.csv: {len(write_variants())} runs', flush=True)
    else:
        part_score()


if __name__ == '__main__':
    main()

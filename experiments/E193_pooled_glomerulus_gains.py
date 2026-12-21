#!/usr/bin/env python3
"""E193, the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once, with odors
left out of all three as the test (experiment_priorities.md E193; planned by a Fable subagent, claude-fable-5-2, spawned
from atlas 2026-12-20 08:51; moved in by atlas 2026-12-20 09:16 under the idle-host rule, inside the line of Tom's
ruling of 2026-12-14 11:20, with validation2's six flies and the APL16 recordings in its loss by his word of 2026-11-29
18:40; the planner's full text in the shared directory's notes/E193_idle_host_planner.md). A fit; no input factor; no
olfsysm change. Only Pratyush's hemibrain.

The base, the wirings and the halves are E190's: the unrefitted family F on its eight wirings (S = real, P1, P2, M1;
T = P3, P4, M2, M3), half a of each panel's flies fitted and half b read (E158's halves: megamat's E136's, the APL16
recordings' E134's first paired split, validation2's six by Remy's two recording groups). The loss is E158's joint loss,
unchanged: the root mean square of megamat's stage error, validation2's six flies' KC-soma error and the APL16 somata's
term (the root mean square of APL on and APL off), each on strength by odor. Every read holds the family's two response
counts on its own panel through E184's panel path (E190's `point_weights` and `hold_and_run`, unchanged).

The cells: Pb (36 gains at APL->bouton), Pk (36 at KC->APL) and Pbk (both, 72); E190's free glomeruli, bounds,
candidates, sizes, steps and secant update. The maps: E184's form, each free glomerulus at x2 on the hemibrain wiring and
M1, on the validation2 and the APL16 inputs (288 reads); megamat's two maps are E184's (APL->bouton) and E190's
(KC->APL), on hand. Four odor folds over all 34 odors: megamat's E184's, the other 17 (validation2's 15, -aPine and
euc) dealt among them by a seeded draw; an odor is left out by name in every panel that has it.

Piece 1 (this commit's scope): the lock; step 0 (no simulation: megamat's falls odor by odor, megamat's points on the
three-panel loss, the family's three-panel loss and its bar, every term's base on every half, the fold assignment, and
the panels' entries reader checked against E158's saved views); part I's five identities on P3; the maps' rows (288)
and part G's (8) listed by `--part plan`; the lanes (E191's protocol: `--part read --lane <host>-<n>`, `--reverse`,
`--max-rss-gb`, exit 75 to be restarted). Piece 2a (amendment p2): the three-panel cell maps, the fits (`--part
advance`: F, with the folds O, megamat's own fit of the two-site cell W, the reads on T and the permuted fits C), and
`--part variants`. Piece 2b (amendment p2b): the score (`--part score`: the classes of every true fit and point,
part G's, the bands and the APL effect of every APL16 read, the letters with their near-ties, the gates' inputs) and
the gated reads (`--part gates`: the label draws, the fitted model and part G's panels, in read_list_gated.csv, which a
lane before piece 2b does not read), and the write-up's tables (`--part writeup`).

Parts (CLI `--part`): lock; amend-p2, amend-p2b (an amendment to experiments/E193_lock.json only; commit it); copy-lock
(the committed lock to results/.../lock.json, refused unless it is the shared copy amended); step0; identity [--which
...]; plan; list; read --lane <host>-<n> [--reverse] [--max-rss-gb G] [--waves ...]; advance; score; gates; writeup;
variants. After the advance's reads on T are in: score, then gates (a gate is decided once, when its inputs are
complete), and score again once the gated reads are in.

Outputs: results/E193_pooled_glomerulus_gains/ (lock.json, profiles/, read_list.csv, read_list_gated.csv,
identity_P3.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, entries/, step0*.{json,csv},
fits.json, gates.json, score.json, score_*.csv, writeup*.{json,csv}); runs in
outputs/E193_pooled_glomerulus_gains/read/ and the archive's data/model_outputs/E193.../read/ (E134's step-3 layout,
with <tag>_factors.parquet and <tag>_boutons.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E193_pooled_glomerulus_gains --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E193_pooled_glomerulus_gains --part step0     # no simulation
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E193_pooled_glomerulus_gains --part identity
    ./venv/bin/python -u -m experiments.E193_pooled_glomerulus_gains --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E193_pooled_glomerulus_gains --part read --lane <host>-<n> [--reverse] \\
        [--max-rss-gb 16]
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E192_fitted_gains_panels as Q
from kcq import harness as H

EXPERIMENT = 'E193_pooled_glomerulus_gains'
SCRIPT = 'experiments/E193_pooled_glomerulus_gains.py'
LOCK_COPY = H.HERE / 'experiments' / 'E193_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-20 08:51'
CANONICAL_NAME = ('the per-glomerulus gains to and from APL fitted on megamat, validation2 and the APL16 panel at once, '
                  'with odors left out of all three as the test')
ENTRY = ("experiment_priorities.md item E193 (planned by " + PLANNER + "; moved in by atlas 2026-12-20 09:16 under the "
         "idle-host rule, inside the line of Tom's ruling of 2026-12-14 11:20, with validation2's six flies and the "
         "APL16 recordings in its loss by his word of 2026-11-29 18:40; verbatim in notes/E193_idle_host_planner.md, "
         "section 3)")
SPEC_NOTE = 'notes/E193_idle_host_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
V2 = 'validation2'
APL16 = 'apl16'
MIXTURES = 'mixtures'
# the inputs mapped here, in the entry's order (the APL16 input first)
MAP_PANELS: Tuple[str, ...] = (APL16, V2)
ALL_PANELS: Tuple[str, ...] = (PANEL, APL16, V2, MIXTURES)
IDENTITY_WIRING = 'P3'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
FAMILY = 'F'
FITTED = 'A1'                                           # the fitted model (the gated wave's 'fitted_model')
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS
MAP_WIRINGS: Tuple[str, ...] = M.MAP_WIRINGS            # ('real', 'M1')
MAP_DOSE = M.MAP_DOSE                                   # x2
BAR = M.BAR                                             # 0.020, megamat's
SE_TIMES = M.SE_TIMES

# ---------------------------------------------------------------------------
# the cells and the sites

MAP_SITES: Tuple[str, ...] = ('aplbouton', 'kcapl')     # APL->bouton first, then KC->APL (the entry's order)
CELLS: Dict[str, Tuple[str, ...]] = {'Pb': ('aplbouton',), 'Pk': ('kcapl',), 'Pbk': ('aplbouton', 'kcapl')}
CELL_WORDS: Dict[str, str] = {
    'Pb': 'one gain per free glomerulus at APL->bouton (36)',
    'Pk': "one gain per free glomerulus at KC->APL, by the claws' glomeruli (36)",
    'Pbk': 'both sites (72)',
}
# megamat's own fits of record (E190's score_points 'record'), the points step 0 reads
MEGAMAT_POINTS: Dict[str, str] = {'B': 'E190f-aplbouton-s2-free-x0p5', 'K': 'E190f-kcapl-s2-free-x2',
                                  'J': 'E190f-joint-s3-free-x0p5'}
MEGAMAT_POINT_CELLS: Dict[str, str] = {'B': 'aplbouton', 'K': 'kcapl', 'J': 'joint'}
# megamat's own shares kept on odors left out at each cell (the entry's "the share rises with the odors"); Pbk's is
# step 5's (W)
MEGAMAT_SHARES: Dict[str, Optional[float]] = {'Pb': -0.34, 'Pk': 0.32, 'Pbk': None}
WITHOUT_ODOR = 'aa'

# part G: E192's context Fk0p5 (the family with APL's breadth weighting at exponent 0.5), linear APL and the gain at
# the claws, on S
G_CONTEXT = 'Fk0p5'
G_ARMS: Tuple[str, ...] = (Q.LINEAR, Q.GAIN_ARM)        # ('base', 'D-c')

# ---------------------------------------------------------------------------
# the readings of the loss, the halves and the bars

MEGAMAT_READINGS: Tuple[str, ...] = ('megamat/pn_dendrite', 'megamat/pn_bouton', 'megamat/kc_claw', 'megamat/kc_soma')
V2_READING = 'validation2/k'
APL16_READINGS: Tuple[str, ...] = ('apl16/on', 'apl16/off')
READINGS: Tuple[str, ...] = MEGAMAT_READINGS + (V2_READING,) + APL16_READINGS
TERMS: Tuple[str, ...] = ('megamat', 'six', 'apl16')     # E158's terms
TERM_READINGS: Dict[str, Tuple[str, ...]] = {'megamat': MEGAMAT_READINGS, 'six': (V2_READING,), 'apl16': APL16_READINGS}
TERM_PANEL: Dict[str, str] = {'megamat': PANEL, 'six': V2, 'apl16': APL16}
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
HALVES: Tuple[str, ...] = ('a', 'b')
HALF_OF_E184: Dict[str, str] = {'a': 'fit', 'b': 'held'}
PANEL_BARS: Dict[str, float] = {'validation2': 0.038, 'mixtures (control)': 0.027, 'apl16 somata, APL on': 0.051,
                                'apl16 somata, APL off': 0.090}
KIWI_SPREAD = 0.117

# ---------------------------------------------------------------------------
# the folds

N_FOLDS = 4
OTHER_FOLD_SEED = 193
OTHER_EXTRA: Tuple[str, ...] = ('-aPine', 'euc')         # the APL16 panel's odors outside megamat and validation2's six

# ---------------------------------------------------------------------------
# the waves and their budgets (the entry's Design); part I's five beside

WAVES: Dict[str, dict] = {
    'M': dict(words='maps at APL->bouton and KC->APL on the APL16 and validation2 inputs', budget=288, piece=1),
    'G': dict(words='the gain at the claws at breadth weighting 0.5 and its base, on S', budget=8, piece=1),
    'F': dict(words='the fits of three cells, at most three steps each', budget=648, piece=2),
    'O': dict(words='four odor folds for each cell', budget=144, piece=2),
    'W': dict(words="megamat's own fit of the two-site cell, with its folds", budget=40, piece=2),
    'T': dict(words="each cell's points on T, and the mixtures on S", budget=120, piece=2),
    'C': dict(words='two fits to odor-permuted flies', budget=72, piece=2),
    'gated': dict(words="label draws (120), the fitted model (64), part G's panels (48)", budget=232, piece=2),
}
GATE_BUDGETS: Dict[str, int] = {'label_draws': 120, 'fitted_model': 64, 'part_g_panels': 48}
N_IDENTITY_READS = 5
BUDGET = 1560
READ_CAP = BUDGET - N_IDENTITY_READS
GATED = 'gated'
IDENTITIES: Tuple[str, ...] = ('Fmegamat', 'Fvalidation2', 'Fapl16', 'B', 'G')
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'kind', 'cell', 'site', 'glomerulus', 'context', 'label', 'arm',
                                 'panel', 'wiring', 'half', 'profiles', 'fit', 'stepno', 'candidate', 'size', 'point',
                                 'fold', 'gate', 'listed', 'listed_host', 'listed_commit')

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E193_pooled_glomerulus_gains/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    d = out_dir() / 'profiles'
    d.mkdir(parents=True, exist_ok=True)
    return d


def entries_dir() -> Path:
    d = out_dir() / 'entries'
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
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb
_put_parquet = M._put_parquet


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir() (written through a temporary file; dicts and lists as JSON)."""
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# names

CONTEXTS: Tuple[str, ...] = (FAMILY, 'A1', G_CONTEXT)


def read_tag(context: str, label: str, panel: str, wiring: str) -> str:
    """'<context>-<label>_<panel>_<wiring>' (E190's form): 'F-E193m-aplbouton-DM2-x2_apl16_real',
    'Fk0p5-D-c_megamat_P1'."""
    if context not in CONTEXTS:
        raise ValueError(f'{context=}')
    if context == G_CONTEXT and label not in G_ARMS:
        raise ValueError(f'{label=}: not an arm of part G')
    if panel not in ALL_PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}')
    return f'{context}-{M._name(label)}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(context, label, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    context, label = head.split('-', 1)
    if read_tag(context, label, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return context, label, panel, wiring


def map_label(site: str, glomerulus: str, dose: float = MAP_DOSE) -> str:
    """'E193m-<site>-<glomerulus>-x<dose>': a map read's label and its profile file's name."""
    return M._name(f'E193m-{site}-{glomerulus}-x{M.mult_label(dose)}')


# ---------------------------------------------------------------------------
# the profile files (E190's format, in this experiment's profiles/)

def write_profile(name: str, site: str, scores: Mapping[str, float]) -> Tuple[Path, str]:
    """profiles/<name>.csv in E183's format (glomerulus, score, site; the nonzero scores sorted by glomerulus), as
    E190's `write_profile`: a file written before is kept when it holds the same text and refused otherwise. Returns
    (path, its sha256)."""
    rows = sorted((str(g), float(v)) for g, v in scores.items() if float(v) != 0.0)
    df = pd.DataFrame([dict(glomerulus=g, score=v, site=site) for g, v in rows], columns=['glomerulus', 'score', 'site'])
    p = profiles_dir() / f'{M._name(name)}.csv'
    text = df.to_csv(index=False)
    if p.exists():
        if p.read_text() != text:
            raise RuntimeError(f'{p}: written before with other scores; remove it by hand if that is meant')
        return p, _sha256_file(p)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, p)
    return p, _sha256_file(p)


def profile_root(name: str) -> Path:
    """Where a profile file lives: E190's profiles/ for E190's labels (megamat's points, read in part I), this
    experiment's otherwise."""
    return M.profiles_dir() if str(name).startswith('E190') else profiles_dir()


def row_profiles(row: Mapping) -> Dict[str, pd.Series]:
    """A listed read's scores by site, each file's sha256 checked against the row's (E183's `load_profile`)."""
    ent = json.loads(str(row.get('profiles') or '{}') or '{}')
    out = {}
    for s, (nm, sha) in ent.items():
        root = profile_root(nm)
        p = root / f'{nm}.csv'
        if not p.exists() or _sha256_file(p) != str(sha):
            raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(sha)[:8]}...)")
        out[s] = M._e183().load_profile(nm, s, root=root)
    return out


# ---------------------------------------------------------------------------
# the planned rows (piece 1: the maps and part G)

def _row(wave: str, kind: str, context: str, label: str, panel: str, wiring: str, **kw) -> dict:
    r = dict(tag=read_tag(context, label, panel, wiring), wave=wave, kind=kind, context=context, label=label,
             panel=panel, wiring=wiring)
    r.update({k: v for k, v in kw.items() if k in LIST_COLUMNS})
    return r


def map_rows(write: bool = True) -> List[dict]:
    """The maps' 288 reads in the entry's order: APL->bouton then KC->APL; within a site the APL16 input, then
    validation2; within an input each of E184's 36 free glomeruli (its lock's order) on the hemibrain wiring and M1;
    each glomerulus at x2 (log-gain ln 2, raw) in the family, read against half a. The profile files are written
    (guarded) where `write`, else only their text's sha256 is computed."""
    rows = []
    free = M.free_glomeruli()
    for site in MAP_SITES:
        prof = {}
        for g in free:
            name = map_label(site, g)
            if write:
                _, sha = write_profile(name, site, {g: float(np.log(MAP_DOSE))})
            else:
                sha = _sha_text(pd.DataFrame([dict(glomerulus=g, score=float(np.log(MAP_DOSE)), site=site)],
                                             columns=['glomerulus', 'score', 'site']).to_csv(index=False))
            prof[g] = json.dumps({site: [name, sha]})
        for panel in MAP_PANELS:
            for g in free:
                name = map_label(site, g)
                for w in MAP_WIRINGS:
                    rows.append(_row('M', 'map', FAMILY, name, panel, w, cell=site, site=site, glomerulus=g,
                                     half='fit', profiles=prof[g]))
    return rows


def g_rows() -> List[dict]:
    """Part G's 8 reads: E192's context Fk0p5, linear APL then the gain at the claws, on S, megamat."""
    return [_row('G', 'arm', G_CONTEXT, arm, PANEL, w, arm=arm, half='fit') for arm in G_ARMS for w in S_WIRINGS]


def planned_rows(write: bool = True) -> List[dict]:
    """Piece 1's planned reads, in order: the maps (M, 288), then part G (8)."""
    return map_rows(write) + g_rows()


# ---------------------------------------------------------------------------
# the folds over the 34 odors

def megamat_folds() -> List[List[str]]:
    """Megamat's four folds: E184's (`fold_odors` of megamat's 17 at its seed 184)."""
    return M._e184().fold_odors(M._megamat_odors())


def panel_odors() -> Dict[str, List[str]]:
    """Each reading's odors as abbreviations (E152's `reading_odors`): megamat's 17, validation2's six's 15, the APL16
    panel's 16."""
    from experiments import E152_odor_sampling as P
    return {PANEL: [H.odor_abbrev(str(o)) for o in M._megamat_odors()],
            V2: [H.odor_abbrev(str(o)) for o in P.reading_odors(V2_READING)],
            APL16: [H.odor_abbrev(str(o)) for o in P.reading_odors(APL16_READINGS[0])]}


def other_odors(odors: Optional[Mapping[str, Sequence[str]]] = None) -> List[str]:
    """The 17 odors outside megamat's, sorted: validation2's six's 15 and the APL16 panel's own (-aPine, euc)."""
    od = panel_odors() if odors is None else odors
    mega = set(od[PANEL])
    out = sorted(({o for o in od[V2]} | {o for o in od[APL16]}) - mega)
    return out


def deal_folds(mega_folds: Sequence[Sequence[str]], others: Sequence[str], seed: int = OTHER_FOLD_SEED
               ) -> List[List[str]]:
    """The four folds over all the odors (pure): megamat's folds, and the other odors (sorted) permuted by
    `np.random.default_rng(seed)` and dealt in turn, each to the fold with the fewest odors so far (the lower index on
    a tie)."""
    folds = [list(f) for f in mega_folds]
    od = sorted(others)
    for i in np.random.default_rng(seed).permutation(len(od)):
        j = int(np.argmin([len(f) for f in folds]))
        folds[j].append(od[i])
    return folds


def folds() -> List[List[str]]:
    """The lock's four folds over the 34 odors (`deal_folds` of E184's megamat folds and `other_odors`)."""
    return deal_folds(megamat_folds(), other_odors())


def fold_of(folds_: Sequence[Sequence[str]]) -> Dict[str, int]:
    """Each odor's fold (pure)."""
    return {o: i for i, f in enumerate(folds_) for o in f}


# ---------------------------------------------------------------------------
# the halves

def half_indices(reading: str, half: str) -> Tuple[int, ...]:
    """A reading's half 'a' / 'b' as indices into E152's `reading_flies` (E158's `halves`, unchanged)."""
    from experiments import E158_calyx_released_panels as G
    return tuple(int(i) for i in G.halves(reading)[half])


def half_flies(reading: str, half: str) -> Tuple[str, ...]:
    from experiments import E152_odor_sampling as P
    fl = P.reading_flies(reading)
    return tuple(fl[i] for i in half_indices(reading, half))


# ---------------------------------------------------------------------------
# the panels' entries by half (validation2's six and the APL16 somata; E158's reading)

_C: Dict[object, object] = {}


def _apl16_cache(half: str):
    """The FlyCache of the APL16 somata's half (E158's `_held_caches` for E134's first paired split alone): the control
    flies' half with APL on and the TNT flies' half with APL off, read together (E152's `_subset_pop`), no fallback."""
    from experiments import E152_odor_sampling as P
    from kcq import stage_readings as R
    key = ('apl16_cache', half)
    if key not in _C:
        fixed = {}
        for r in APL16_READINGS:
            k = P.READINGS[r].key
            st, pan, cond = k.split('/')
            fixed[(st, pan, cond)] = P._subset_pop(k, half_flies(r, half))
            for c in R.CONDITIONS:
                fixed.setdefault((st, pan, c), None)
        _C[key] = R.FlyCache(fixed=fixed, fallback=False)
    return _C[key]


def panel_views(run, panel: str, wiring: str, half: str) -> Dict[str, Dict[str, pd.Series]]:
    """A run's KC-soma strength views on a panel, read by a half's own reading (E158's `read_validation2` and
    `read_heldout`): validation2's six through E151's `read_population` with the half's flies setting the curve and
    the noise and set k's reference; the APL16 somata through E134's lock with E134's first paired split's half of the
    control flies (APL on) and of the TNT flies (APL off) read together, each against E152's `heldout_reference`.
    Returns {reading: {strength part: Series by odor (abbreviation)}}."""
    from experiments import E136_stage_population_fit as F
    from experiments import E151_validation2_other_flies as E151
    from experiments import E152_odor_sampling as P
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    if half not in HALVES:
        raise ValueError(f'{half=}')
    out = {}
    if panel == V2:
        pop = E151.read_population(run, wiring, E151._fly_cache(half_flies(V2_READING, half)))
        v, _ = E151.score_population(pop, E151.set_reference('k'))
        out[V2_READING] = {q: v[q] for q in STRENGTH_PARTS if q in v}
    elif panel == APL16:
        rd = R.read_run(run, stages=['kc_soma'], lock=E151._e134_lock(), flies=_apl16_cache(half),
                        seed_index=F.seed_index(wiring))
        for r in APL16_READINGS:
            key = tuple(P.READINGS[r].key.split('/'))
            pop = rd.populations.get(key)
            if pop is None:
                raise RuntimeError(f'{getattr(run, "tag", run)}: no {r} read ({rd.skipped})')
            v = PF.reference_views(pop, P.heldout_reference(r, list(pop.values.columns)))
            out[r] = {q: v[q] for q in STRENGTH_PARTS if q in v}
    else:
        raise ValueError(f'{panel=}: the panels read here are validation2 and the APL16 input')
    return {r: {q: s.rename(index=lambda o: H.odor_abbrev(str(o))) for q, s in d.items()} for r, d in out.items()}


def fly_parts(reading: str) -> Dict[str, pd.DataFrame]:
    """A held-out reading's flies' strength parts (E152's saved flies_<reading>.parquet: flies x odors per part), the
    odors as abbreviations."""
    from experiments import E152_odor_sampling as P
    key = ('fly_parts', reading)
    if key not in _C:
        fl = pd.read_parquet(P.views_dir() / f'flies_{P.safe(reading)}.parquet')
        fp = P._split_wide(fl, ['fly'])
        _C[key] = {q: df.rename(columns=lambda o: H.odor_abbrev(str(o))) for q, df in fp.items()
                   if q in STRENGTH_PARTS}
    return _C[key]


def panel_reference(reading: str, half: str) -> pd.DataFrame:
    """A held-out reading's reference on a half (E152's `part_view` on the whole panel): per strength part and odor, the
    half's mean of the flies' values (E152's `restrict` 'own': each fly's values over its mean on the panel) and the
    part's one-fly unit of all the flies (kcq.population_fit's). Rows (stage=reading, part, entry) with 'view',
    'odors', 'mean', 'unit', 'n_views' (1) and 'n_parts' (2): E184's `Entries` frame without values."""
    from experiments import E152_odor_sampling as P
    from kcq import population_fit as PF
    key = ('ref', reading, half)
    if key in _C:
        return _C[key]
    fp = fly_parts(reading)
    odors = [H.odor_abbrev(str(o)) for o in P.reading_odors(reading)]
    idx = half_indices(reading, half)
    rows = []
    for q in STRENGTH_PARTS:
        Fq = P.restrict(fp[q], q, odors, 'own')
        A = Fq.to_numpy(dtype=float)
        unit = float(PF._one_fly_unit(A))
        w = np.zeros(A.shape[0])
        w[list(idx)] = 1.0 / len(idx)
        fin = np.isfinite(A)
        with np.errstate(invalid='ignore', divide='ignore'):
            mu = (w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float))
        for o, m in zip(Fq.columns, mu):
            rows.append(dict(stage=reading, part=q, entry=str(o), view='strength', odors=str(o), mean=float(m),
                             unit=unit, n_views=1, n_parts=len(STRENGTH_PARTS)))
    _C[key] = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
    return _C[key]


def panel_entries(runs: Mapping[str, object], panel: str, half: str):
    """E184's `Entries` of a panel's runs ({column: run}; a column a wiring or one read, its wiring the run's own)
    against a half's references: validation2's six (one stage, 'validation2/k') or the APL16 somata (two stages, APL on
    and off), strength by odor; E184's `entry_weights`, `residuals` and `errors_of` then give the term (validation2's
    six's error, the root mean square of APL on and off). Each run's views are E152's `restrict` 'own' of
    `panel_views`."""
    from experiments import E152_odor_sampling as P
    E184 = M._e184()
    readings = (V2_READING,) if panel == V2 else APL16_READINGS
    frame = pd.concat([panel_reference(r, half) for r in readings])
    for c, run in runs.items():
        w = str(getattr(run, 'wiring', None) or (run.info or {}).get('wiring') or c)
        vs = panel_views(run, panel, w, half)
        vals = []
        for r in readings:
            ref = panel_reference(r, half)
            for q in STRENGTH_PARTS:
                ents = list(ref.index.get_level_values('entry')[ref.index.get_level_values('part') == q])
                row = pd.DataFrame([vs[r][q].reindex(ents).to_numpy(dtype=float)], columns=ents)
                vals.extend(P.restrict(row, q, ents, 'own').iloc[0].to_numpy(dtype=float).tolist())
        frame[c] = np.asarray(vals, dtype=float)
    return E184.Entries(frame=frame, stages=readings)


def term_error(E, column) -> float:
    """A panel's term from its Entries and one column of values (or an array): E184's `errors_of`'s 'stage_error'
    (validation2's six's strength error; the root mean square of APL on and off)."""
    E184 = M._e184()
    v = E.frame[column].to_numpy(dtype=float) if isinstance(column, str) else np.asarray(column, dtype=float)
    return float(E184.errors_of(E, E184.residuals(E, v))['stage_error'])


def three_panel_loss(terms: Mapping[str, float]) -> float:
    """E158's joint loss of three terms (E158's `loss` 'joint': the root mean square of megamat's, the six's and the
    APL16 somata's terms)."""
    a = np.asarray([float(terms[t]) for t in TERMS], dtype=float)
    return float(np.sqrt(np.mean(a ** 2))) if np.isfinite(a).all() else float('nan')


# ---------------------------------------------------------------------------
# the read path, the read list, the lanes

def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: a map read (or any read with profiles) E190's `point_weights` of its
    profiles (`row_profiles`) and E190's `hold_and_run` (E184's `hold_and_run_panel` off megamat, E183's
    `hold_and_run` on megamat) in its context; a part G read E192's `d_weights` at Fk0p5 and E191's
    `hold_and_run_arm` from the family's start. Adds 'weights', 'base_weights', 'W', 'factor_record'."""
    ctx, wiring, panel, tag = str(row['context']), str(row['wiring']), str(row['panel']), str(row['tag'])
    label = f'E193 {tag}'
    if ctx == G_CONTEXT:
        arm = str(row['label'])
        w, bw, W, rec = Q.d_weights(G_CONTEXT, wiring)
        rr = N.hold_and_run_arm(FAMILY, wiring, panel, arm, w, W, label)
    else:
        profs = row_profiles(row)
        w, bw, W, rec = M.point_weights(ctx, wiring, profs)
        if ctx == FITTED and panel != PANEL:
            rr = Q.hold_and_run_fitted_panel(wiring, panel, w, label)
        else:
            rr = M.hold_and_run(ctx, wiring, panel, w, W, label)
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


READ_LIST = 'read_list.csv'
READ_LIST_GATED = 'read_list_gated.csv'


def _read_list_file(name: str) -> pd.DataFrame:
    p = out_dir() / name
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def read_list() -> pd.DataFrame:
    """read_list.csv and read_list_gated.csv after it (the folder made `fresh` first), every column as text but 'order'.
    The gated reads (piece 2b) are kept in a file of their own, so that a lane at a commit before piece 2b, which reads
    read_list.csv alone, never takes one."""
    fresh(out_dir())
    parts = [_read_list_file(READ_LIST), _read_list_file(READ_LIST_GATED)]
    got = [p for p in parts if len(p)]
    if not got:
        return parts[0]
    return pd.concat(got, ignore_index=True) if len(got) > 1 else got[0]


def _list_file_of(row: Mapping) -> str:
    return READ_LIST_GATED if str(row.get('wave', '')) == GATED else READ_LIST


def append_reads(rows: Sequence[dict], cap: int = READ_CAP, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to the read list after the last (a gated row to read_list_gated.csv, every other to read_list.csv; a
    tag listed before kept as it is), refusing past the cap, a wave's budget or a gate's (GATE_BUDGETS), over both
    files. Returns the list."""
    budgets = {w: int(d['budget']) for w, d in WAVES.items()} if budgets is None else dict(budgets)
    old = read_list()
    have = set(old['tag']) if len(old) else set()
    new, seen = [], set()
    for r in rows:
        if r['tag'] in have or r['tag'] in seen:
            continue
        seen.add(r['tag'])
        new.append({k: ('' if r.get(k) is None else r.get(k)) for k in LIST_COLUMNS})
    if not new:
        return old
    start = int(old['order'].max()) + 1 if len(old) else 0
    stamp = dict(listed=_now(), listed_host=_host(), listed_commit=str(H.code_commits().get('queue_commit', '')))
    for i, r in enumerate(new):
        r.update(order=start + i, **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    gated = df[df['wave'] == GATED]
    over.update({f'gate {g}': n for g, n in gated.groupby('gate').size().to_dict().items()
                 if n > GATE_BUDGETS.get(g, 0)} if len(gated) else {})
    if len(df) > int(cap) or over:
        raise RuntimeError(f"the read list would pass the cap ({len(df)} of {cap}) or a wave's budget ({over})")
    files = np.array([_list_file_of(r) for r in df.to_dict('records')], dtype=object)
    for name in (READ_LIST, READ_LIST_GATED):
        if not any(_list_file_of(r) == name for r in new):
            continue
        tmp = out_dir() / f'.{name}.{_host()}.{os.getpid()}.tmp'
        df[files == name][list(LIST_COLUMNS)].to_csv(tmp, index=False)
        os.replace(tmp, out_dir() / name)
    return df


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f, float_precision='round_trip') for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read by its tag (E134's step-3 layout; this experiment's read folders by default), None if absent."""
    from kcq import stage_readings as R
    dirs = list(dirs) if dirs is not None else read_dirs()
    fresh(*dirs)
    try:
        return R.load_step3_run(tag, dirs=dirs)
    except (FileNotFoundError, ValueError):
        return None


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I: a read in the family E190's (E183's panel identity for
    the family on validation2 and the APL16 input); a part G read E192's for its context Fk0p5 (E191's part I); a read
    at the fitted model E190's (E171's of A1) and, off megamat, E192's amendment a1's three identities (its path,
    `hold_and_run_fitted_panel`)."""
    ctx, panel = str(row['context']), str(row['panel'])
    if ctx == G_CONTEXT:
        return Q.identities_of_record(dict(context=G_CONTEXT, panel=panel))
    out = M.identities_of_record(dict(context=ctx, panel=panel))
    if ctx == FITTED and panel != PANEL:
        try:
            out['E192 a1'] = Q.identity_state(Q.require_lock(check_git=False), Q.A1_IDENTITIES)
        except PermissionError as e:
            out['E192 a1'] = f'not readable ({e})'
    return out


def row_ready(row: Mapping, lock: Mapping) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: part I's five exact under the lock (a failed one is outcome (z)
    and stops everything), a gated read amendment p2b in the lane's lock, and the identities of record it stands on
    (`identities_of_record`)."""
    st = identity_state(lock)
    if st != 'exact':
        return False, f'part I is {st}'
    if str(row.get('wave', '')) == GATED and PIECE2B_KEY not in lock:
        return False, "amendment p2b is not in this lane's lock"
    for k, s in identities_of_record(row).items():
        if s != 'exact':
            return False, f'{k} is {s}'
    return True, ''


ROW_META: Tuple[str, ...] = ('wave', 'kind', 'cell', 'site', 'glomerulus', 'context', 'label', 'arm', 'panel', 'wiring',
                             'half', 'fit', 'stepno', 'candidate', 'size', 'point', 'fold', 'gate')


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance) in
    provenance_read_<host>_<lane>.json (E192's `save_read` with E193's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183, F = M._e161(), M._e183(), M._e136()
    tag = str(row['tag'])
    wiring, panel, ctx = str(row['wiring']), str(row['panel']), str(row['context'])
    out, hd, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    gain = ctx == G_CONTEXT and str(row['label']) == Q.GAIN_ARM
    bracket = list(N.GAIN_APL_BRACKET) if gain else list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket'])
    start = FITTED if ctx == FITTED else FAMILY
    info = _js(dict(model='C2', reading='read', experiment=EXPERIMENT, tag=tag, **meta, start=start,
                    profiles=str(row.get('profiles') or ''), params=p, params_off=poff,
                    start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                    apl_bracket=bracket, form=rr.get('form'), factor_record=rr.get('factor_record'),
                    hold={k: v for k, v in hd.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    if ctx == FITTED and panel != PANEL:
        st = rr['start_run']
        info.update(path="E192's hold_and_run_fitted_panel from E136's saved A1 run on the panel and wiring",
                    start_run_json_sha256=next((f.get('sha256') for f in getattr(st, 'files', None) or []
                                                if str(f.get('path', '')).endswith(f'{st.tag}_run.json')), None))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    fr = (rr.get('factor_record') or {}).get('parts') or []
    rec = dict(tag=tag, **meta, start=start, profiles=str(row.get('profiles') or ''), hold_form=E161.HOLD_FORM,
               exponent=Q.D_CONTEXTS[G_CONTEXT]['exponent'] if ctx == G_CONTEXT else Q.FAMILY_EXP,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = {}
    if panel == PANEL:
        co = E183.read_coresponse(rr, tag, wiring)
    elif panel == V2:
        co = E183.read_coresponse(rr, tag, wiring, panel, M._e189().V2_CO_READING)
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hd['thr_factor'], apl_factor=hd['apl_factor'], at_bound_thr=hd['at_bound_thr'],
               at_bound_apl=hd['at_bound_apl'], hold_n_sims=hd['n_sims'],
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               breadth_span=(rr.get('factor_record') or {}).get('breadth_span'),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               wKCAPL_sum_ratio=float(tab.wKCAPL_kc.sum() / tab.wKCAPL_kc_base.sum()),
               wAPLPN_sum_ratio=float(bt.wAPLPN.sum() / bt.wAPLPN_base.sum()),
               wPNAPL_sum_ratio=float(bt.wPNAPL.sum() / bt.wPNAPL_base.sum()),
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS}, **co,
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read of piece 1's waves is one of the lock's planned reads with the lock's wave,
    context, label, panel, wiring and profiles, and every gated read is one its gate listed (gates.json: the gate's
    record of the tag, with its context, label, panel, wiring and profiles, the gate's context and panels, and
    amendment p2b in the lock); piece 2a's rows (F, O, W, T, C) are listed by the advance from fits.json and not
    checked here."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    keys = ('wave', 'context', 'label', 'panel', 'wiring', 'profiles')
    gates = None
    for r in rl.to_dict('records'):
        if str(r['wave']) == GATED:
            if PIECE2B_KEY not in lock:
                raise RuntimeError(f"{r['tag']}: a gated read under a lock without amendment p2b")
            gates = load_gates() if gates is None else gates
            g = str(r.get('gate', ''))
            rec = ((gates.get(g) or {}).get('rows') or {}).get(str(r['tag']))
            if rec is None or any(_text(rec.get(k)) != _text(r.get(k)) for k in GATE_ROW_KEYS):
                raise RuntimeError(f"{r['tag']}: a gated read that its gate did not list")
            if str(r['context']) != GATE_CONTEXT.get(g) or str(r['panel']) not in GATE_PANELS.get(g, ()):
                raise RuntimeError(f"{r['tag']}: a gated read outside its gate's context or panels")
            continue
        if WAVES.get(str(r['wave']), {}).get('piece') != 1:
            continue
        f = fixed.get(r['tag'])
        if f is None or any(_text(f.get(k)) != _text(r.get(k)) for k in keys):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")


def _text(x) -> str:
    """A list cell as text, '' for None and NaN."""
    return '' if x is None or (isinstance(x, float) and np.isnan(x)) else str(x)


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed
    elsewhere; released on failure), refused unless it is ready (`row_ready`). Prints its completion line."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E193 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row)
        out = save_read(row, rr, lane, lock)
        print(f"E193 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, rate on {out['rate_on']:.4f} / off "
              f"{out['rate_off']:.4f}, hold x{out['thr_factor']:.4g} / x{out['apl_factor']:.4g} in "
              f"{out['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `waves` where given), by claims, skipping
    what is done, claimed elsewhere or not ready, under the committed lock and an exact part I (a failed one stops the
    lane: outcome (z)). The list is read again when the lane reaches its end; the lane ends when none is left to it.
    After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads
    made."""
    lock = require_lock()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E193's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f'E193 lane {lane}: part I is not recorded exact under this lock; no read runs yet')
        return 0
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        if waves:
            rl = rl[rl['wave'].isin(waves)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock)[0]]
        if not todo:
            if rows:
                log(f'E193 lane {lane}: {len(rows)} listed reads not ready here ({row_ready(rows[0], lock)[1]})')
            break
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, reclaim, set(reads_table()['tag'].astype(str)))
        if out is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E193 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E193 lane {lane}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by wave and state."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    if len(rl):
        log(rl.groupby(['wave', 'panel', 'state']).size().to_string())
        log(f'{len(rl)} reads listed of the cap {READ_CAP} ({BUDGET} with part I\'s {N_IDENTITY_READS})')
    else:
        log('E193: no reads listed')
    return rl


def part_plan(log=print) -> pd.DataFrame:
    """Lists the lock's planned reads of piece 1 (no simulation), in its order: the maps (M, 288), then part G (8);
    each profile file's sha256 checked against the lock's."""
    lock = require_lock()
    rows = [dict(r) for r in (lock.get('reads') or {}).get('planned') or []]
    for r in rows:
        for _, (nm, sha) in json.loads(str(r.get('profiles') or '{}') or '{}').items():
            p = profile_root(nm) / f'{nm}.csv'
            if not p.exists() or _sha256_file(p) != sha:
                raise RuntimeError(f"profiles/{nm}.csv is not the lock's (sha256 {sha[:8]}...)")
    rl = append_reads(rows)
    check_listed(rl, lock)
    log(f'E193 plan: {len(rl)} reads listed ({rl.groupby("wave").size().to_dict()})')
    return rl


# ---------------------------------------------------------------------------
# part I

def identity_zero(panel: str) -> dict:
    """'F<panel>': every score 0 at all five sites through E190's `point_weights` and `hold_and_run` in the family on
    the panel on P3, against the family's saved run on it (E171's start, the run the hold starts from). Exact with 0
    differing counts and responses (the entry's); E189's `identity_b_record` beside (factors exactly 1, the weights
    the base's)."""
    E183 = M._e183()
    w, bw, W, _ = M.point_weights(FAMILY, IDENTITY_WIRING, M.zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = M.hold_and_run(FAMILY, IDENTITY_WIRING, panel, w, W, f'E193 identity F {panel}')
    b = M._e189().identity_b_record(rr, same)
    rec = dict(against=b['against'], against_source=b['against_source'],
               differ=Q.counts_differ(rr['out'], rr['start_run']), thr_factor=b['thr_factor'],
               apl_factor=b['apl_factor'], hold_n_sims=b['hold_n_sims'], weights_are_base=same,
               params_equal_start=b['params_equal_start'], exact_e189=b['exact'], seconds=rr['seconds'],
               peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


def identity_b() -> dict:
    """'B': megamat's APL->bouton point (E190f-aplbouton-s2-free-x0p5, E190's files by their sha256) through this
    experiment's read path in the family on megamat on P3, against E190's saved read of it there. Exact with 0 differing
    counts and responses; E188's `identity_record` beside (the held parameters the saved read's)."""
    lab = MEGAMAT_POINTS['B']
    tag190 = M.read_tag(FAMILY, lab, PANEL, IDENTITY_WIRING)
    saved = M.load_run(tag190)
    if saved is None:
        raise FileNotFoundError(f"E190's saved read {tag190} is not on hand")
    prof = Q.e190_profiles(lab)
    row = dict(tag=f'identity-{tag190}', context=FAMILY, label=lab, panel=PANEL, wiring=IDENTITY_WIRING,
               profiles=json.dumps({s: list(v) for s, v in prof.items()}))
    rr = run_read(row)
    e = M._e188().identity_record(rr, saved)
    rec = dict(against=tag190, profiles=prof, differ=Q.counts_differ(rr['out'], saved),
               params_equal_saved=e['params_equal_saved'], params_off_equal_saved=e['params_off_equal_saved'],
               thr_factor=e['thr_factor'], apl_factor=e['apl_factor'], hold_n_sims=e['hold_n_sims'],
               exact_e188=e['exact'], weights_sha256_equal_saved=e['weights_sha256_equal_saved'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


def identity_g() -> dict:
    """'G': the gain at the claws at breadth weighting 0.5 (Fk0p5, D-c) through this experiment's read path on megamat
    on P3, against E192's saved read Fk0p5-D-c_megamat_P3. Exact with 0 differing counts and responses; the hold's
    factors and the parameters' equality with the saved read's beside."""
    tag192 = Q.read_tag(G_CONTEXT, Q.GAIN_ARM, PANEL, IDENTITY_WIRING)
    saved = Q.load_run(tag192)
    if saved is None:
        raise FileNotFoundError(f"E192's saved read {tag192} is not on hand")
    row = dict(tag=f'identity-{tag192}', context=G_CONTEXT, label=Q.GAIN_ARM, panel=PANEL, wiring=IDENTITY_WIRING)
    rr = run_read(row)
    info = saved.info or {}
    rec = dict(against=tag192, against_source=getattr(saved, 'source', None), differ=Q.counts_differ(rr['out'], saved),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), params_equal_saved=_js(rr['params']) == _js(info.get('params')),
               params_off_equal_saved=_js(rr['params_off']) == _js(info.get('params_off')),
               breadth_span=(rr.get('factor_record') or {}).get('breadth_span'), seconds=rr['seconds'],
               peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


IDENTITY_FUNCS = {
    'Fmegamat': lambda: identity_zero(PANEL), 'Fvalidation2': lambda: identity_zero(V2),
    'Fapl16': lambda: identity_zero(APL16), 'B': identity_b, 'G': identity_g,
}


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those either was amended from (E190's `_lock_chain`)."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def part_identity(which: Sequence[str] = IDENTITIES, write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends, merged with the others' records made
    under the same lock (or one it was amended from)."""
    lock = require_lock()
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(IDENTITY_FUNCS[k]())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E193 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in IDENTITIES if x in rec}
        if write:
            _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = IDENTITIES) -> str:
    """'exact' (each identity of `which` exact under the lock), 'failed' (any failed) or 'missing'."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec:
        return 'missing'
    chain = _lock_chain(lock)
    ex = []
    for k in which:
        r = rec.get(k) or {}
        ex.append(r.get('exact') if (r.get('lock_sha256') or rec.get('lock_sha256')) in chain else None)
    if any(x is False for x in ex):
        return 'failed'
    return 'exact' if all(x is True for x in ex) else 'missing'


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def megamat_frame(half: str):
    """E184's cached base frame of the family's megamat runs on the eight wirings against a half ('a' E136's fit half,
    'b' its held-out half): E184's Entries, a column per wiring."""
    return M._e184().base_frame(HALF_OF_E184[half])


def _cached(path: Path, index: pd.Index, compute) -> Optional[np.ndarray]:
    """A column of entry values cached in `path` (a parquet with 'value'), aligned to `index`; `compute` gives a Series
    (or None while its run is missing)."""
    if path.exists():
        return pd.read_parquet(path)['value'].reindex(index).to_numpy(dtype=float)
    s = compute()
    if s is None:
        return None
    s = s.reindex(index)
    _put_parquet(pd.DataFrame({'value': s}), path)
    return s.to_numpy(dtype=float)


def megamat_values(name: str, loader, wiring: str, half: str) -> Optional[np.ndarray]:
    """A run's megamat strength entries on its wiring against a half, aligned to `megamat_frame(half)` (E184's
    `read_entries`), cached in entries/megamat__<name>_<wiring>_<half>.parquet; `loader()` gives the run (None while
    it is not saved). E190's own cache of a read (its entries/<tag>_<fit|held>.parquet) is read where present."""
    E184 = M._e184()
    E0 = megamat_frame(half)

    def compute():
        if name.startswith('E190:'):
            p190 = M.out_dir() / 'entries' / f'{name[5:]}_{HALF_OF_E184[half]}.parquet'
            if p190.exists():
                return pd.read_parquet(p190)['value']
        run = loader()
        if run is None:
            return None
        return E184.read_entries({wiring: run}, HALF_OF_E184[half], stages=E0.stages).frame[wiring]

    return _cached(entries_dir() / f'megamat__{name.replace(":", "-")}_{wiring}_{half}.parquet', E0.frame.index,
                   compute)


def panel_frame(panel: str, half: str):
    """The empty Entries frame of a panel against a half (validation2's six, or the APL16 somata with APL on and off)."""
    readings = (V2_READING,) if panel == V2 else APL16_READINGS
    return M._e184().Entries(frame=pd.concat([panel_reference(r, half) for r in readings]), stages=readings)


def panel_values(name: str, loader, panel: str, wiring: str, half: str) -> Optional[np.ndarray]:
    """A run's panel strength entries against a half (`panel_entries`), aligned to `panel_frame(panel, half)`, cached
    in entries/<panel>__<name>_<wiring>_<half>.parquet; None while the run is not saved."""
    E0 = panel_frame(panel, half)

    def compute():
        run = loader()
        if run is None:
            return None
        return panel_entries({wiring: run}, panel, half).frame[wiring]

    return _cached(entries_dir() / f'{panel}__{name.replace(":", "-")}_{wiring}_{half}.parquet', E0.frame.index,
                   compute)


def family_megamat_loader(wiring: str):
    """The family's saved megamat run on a wiring (E184's `base_runs`, the runs of its base frame)."""
    return lambda: M._e184().base_runs(FAMILY, [wiring])[wiring]


def family_loader(panel: str, wiring: str):
    """The family's saved run on a panel and wiring: E171's start of F (the run every read's hold starts from)."""
    return lambda: M._e171().start_of(FAMILY, wiring, panel)[1]


def values_by_term(loaders: Mapping[str, object], name_of, wirings: Sequence[str], half: str
                   ) -> Optional[Dict[str, Dict[str, np.ndarray]]]:
    """Entries per term and wiring against a half: {term: {wiring: values}}, from `loaders[panel](wiring)` (each a
    callable giving the run, or None), cached under `name_of(panel, wiring)`; None while any run is missing."""
    out: Dict[str, Dict[str, np.ndarray]] = {}
    for t in TERMS:
        panel = TERM_PANEL[t]
        out[t] = {}
        for w in wirings:
            ld, name = loaders[panel](w), name_of(panel, w)
            v = (megamat_values(name, ld, w, half) if panel == PANEL else panel_values(name, ld, panel, w, half))
            if v is None:
                return None
            out[t][w] = v
    return out


def term_frames(half: str) -> Dict[str, object]:
    """Each term's Entries frame against a half (megamat's E184 base frame, the panels' `panel_frame`)."""
    return {'megamat': megamat_frame(half), 'six': panel_frame(V2, half), 'apl16': panel_frame(APL16, half)}


def term_errors(frames: Mapping[str, object], vals: Mapping[str, np.ndarray],
                weights: Optional[Mapping[str, np.ndarray]] = None, drop_odors: Sequence[str] = ()) -> dict:
    """Each term's error and the three-panel loss of one set of values per term (a wiring's, or a mean view), E184's
    `residuals` and `errors_of` (each stage's error beside); `weights` fixed entry weights per term (E190's maps' form:
    the family's), else E184's own."""
    E184 = M._e184()
    out = {}
    for t in TERMS:
        E = frames[t]
        r = E184.residuals(E, vals[t], weights=None if weights is None else weights[t])
        e = E184.errors_of(E, r, drop_odors)
        out[t] = e['stage_error']
        out.update({f'{t}:{k}': v for k, v in e.items() if k != 'stage_error'})
    out['loss'] = three_panel_loss(out)
    return out


def mean_view(per_wiring: Mapping[str, np.ndarray], wirings: Sequence[str]) -> np.ndarray:
    """The NaN-aware mean of the wirings' entries (E184's `s_mean`)."""
    A = np.array([per_wiring[w] for w in wirings])
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(fin.any(axis=0), np.where(fin, A, 0.0).sum(axis=0) / fin.sum(axis=0), np.nan)


def readings_of(vals: Mapping[str, Mapping[str, Mapping[str, np.ndarray]]], frames: Mapping[str, Mapping[str, object]],
                drop_odors: Sequence[str] = ()) -> dict:
    """The readings of a name: 'S_a' (S's mean views against half a, where fitted), 'T_b' and 'T_a' (the mean of T's
    per-wiring errors, E190's form, with T's mean views as '<reading>_common' beside), 'all8_b', and per wiring
    against both halves. `vals[half][term][wiring]`, `frames[half][term]`."""
    out = {}
    for half in HALVES:
        v = vals.get(half)
        if not v:
            continue
        wirings = list(v['megamat'])
        out[f'per_wiring_{half}'] = {w: term_errors(frames[half], {t: v[t][w] for t in TERMS}, None, drop_odors)
                                     for w in wirings}
        for nm, ws in (('S', S_WIRINGS), ('T', T_WIRINGS), ('all8', ALL_WIRINGS)):
            if not all(w in wirings for w in ws):
                continue
            per = [out[f'per_wiring_{half}'][w] for w in ws]
            keys = [k for k in per[0]]
            out[f'{nm}_{half}'] = {k: float(np.mean([p[k] for p in per])) for k in keys}
            out[f'{nm}_{half}_common'] = term_errors(frames[half], {t: mean_view(v[t], ws) for t in TERMS}, None,
                                                     drop_odors)
    return out


def family_readings(log=print) -> dict:
    """The family's readings on the three-panel loss (`readings_of`) on the eight wirings against both halves, from its
    saved runs (E184's base frame at megamat, E171's starts on the panels)."""
    E0 = {h: megamat_frame(h) for h in HALVES}
    vals = {}
    for h in HALVES:
        vals[h] = {'megamat': {w: (E0[h].frame[w].to_numpy(dtype=float) if w in E0[h].frame.columns else
                                   megamat_values('F', family_megamat_loader(w), w, h)) for w in ALL_WIRINGS}}
        for t, panel in (('six', V2), ('apl16', APL16)):
            vals[h][t] = {w: panel_values('F', family_loader(panel, w), panel, w, h) for w in ALL_WIRINGS}
    frames = {h: term_frames(h) for h in HALVES}
    return dict(readings_of(vals, frames), vals=vals, frames=frames)


def spread(values: Sequence[float]) -> float:
    """The SD (ddof 1) of per-wiring values."""
    return float(np.std(np.asarray(values, dtype=float), ddof=1))


def step0_record(log=print) -> dict:
    """Of record (no simulation): the family's three-panel loss and every term on every half (S against half a, T
    against both, the eight wirings and each wiring), the three-panel loss's bar (the SD over the eight wirings of the
    family's per-wiring loss against half b; OPEN_POINTS 'three_panel_bar'), each term's spread likewise, and the fold
    assignment with each fold's odors per panel."""
    fr = family_readings(log)
    pb = fr['per_wiring_b']
    bar = spread([pb[w]['loss'] for w in ALL_WIRINGS])
    od = panel_odors()
    fl = folds()
    rec = dict(readings={k: v for k, v in fr.items() if k not in ('vals', 'frames')}, three_panel_bar=bar,
               term_spreads_b={t: spread([pb[w][t] for w in ALL_WIRINGS]) for t in TERMS},
               folds=[dict(fold=i, odors=f, **{p: [o for o in f if o in set(od[p])] for p in (PANEL, V2, APL16)})
                      for i, f in enumerate(fl)])
    log(f"E193 step 0 record: the family's three-panel loss S_a {fr['S_a_common']['loss']:.4f} (terms "
        f"{ {t: round(fr['S_a_common'][t], 4) for t in TERMS} }), T_b {fr['T_b']['loss']:.4f}, T_a "
        f"{fr['T_a']['loss']:.4f}, all8_b {fr['all8_b']['loss']:.4f}; the bar {bar:.4f}")
    return rec


def e190_loader(label: str, wiring: str):
    """A megamat read of E190's at the family, by its label (None while not on hand)."""
    return lambda: M.load_run(M.read_tag(FAMILY, label, PANEL, wiring))


def e192_loader(label: str, panel: str, wiring: str):
    """A panel read of E192's part P at the family (P1), by E190's label (None while not on hand)."""
    return lambda: Q.load_run(Q.read_tag(FAMILY, label, panel, wiring))


def odor_parts(E, r_point: np.ndarray, r_base: np.ndarray) -> pd.DataFrame:
    """Each (stage, odor)'s part of a fall (pure): the change of the weighted residuals' sum of squares over the odor's
    entries at the stage (the stage's error squared over the number of stages, E184's form), and its share of the
    change of the loss squared (positive a fall)."""
    st = np.asarray(E.frame.index.get_level_values('stage'))
    od = [o[0] if o else '' for o in E.odors_of()]
    d = np.asarray(r_base, dtype=float) ** 2 - np.asarray(r_point, dtype=float) ** 2
    df = pd.DataFrame(dict(stage=st, odor=od, fall_sq=d)).groupby(['stage', 'odor'], sort=False)['fall_sq'].sum()
    tot = float(np.sum(d))
    out = df.reset_index()
    out['share'] = out['fall_sq'] / tot if tot != 0 else np.nan
    return out


def step0_falls(log=print) -> pd.DataFrame:
    """Megamat's falls odor by odor (a lead): for megamat's fits of record at APL->bouton (B), at KC->APL (K) and
    jointly (J), from E190's saved reads at the family: each (stage, odor)'s part of the fall (`odor_parts`) on S's mean
    views against half a and on T against half b (the mean over T's wirings of each wiring's part), and the fall with
    aa's entry left out (E184's 'aa's alone': the stage error's fall on T against half b beyond the bar and twice its
    standard error, and inside the bar without aa's entries). Rows per point, reading, stage and odor; the summary in
    the attrs."""
    E184 = M._e184()
    rows, summary = [], {}
    for k, lab in MEGAMAT_POINTS.items():
        got = {}
        for h, ws in (('a', S_WIRINGS), ('b', T_WIRINGS)):
            E0 = megamat_frame(h)
            got[h] = {w: megamat_values(f'E190:{M.read_tag(FAMILY, lab, PANEL, w)}', e190_loader(lab, w), w, h)
                      for w in ws}
        if any(v is None for d in got.values() for v in d.values()):
            log(f'E193 step 0 falls: {k} ({lab}) not on hand on every wiring')
            continue
        Ea, Eb = megamat_frame('a'), megamat_frame('b')
        va = mean_view(got['a'], S_WIRINGS)
        v0a = E184.s_mean(Ea, list(S_WIRINGS))
        w0 = E184.entry_weights(Ea, v0a)
        ra, r0a = E184.residuals(Ea, va, weights=w0), E184.residuals(Ea, v0a, weights=w0)
        p = odor_parts(Ea, ra, r0a).assign(point=k, label=lab, reading='S_a')
        rows.append(p)
        per = []
        ch, ch_wo = [], []
        for w in T_WIRINGS:
            rb = E184.residuals(Eb, got['b'][w])
            r0b = E184.residuals(Eb, Eb.frame[w].to_numpy(dtype=float))
            per.append(odor_parts(Eb, rb, r0b).set_index(['stage', 'odor'])['fall_sq'])
            ch.append(E184.errors_of(Eb, rb)['stage_error'] - E184.errors_of(Eb, r0b)['stage_error'])
            ch_wo.append(E184.errors_of(Eb, rb, (WITHOUT_ODOR,))['stage_error']
                         - E184.errors_of(Eb, r0b, (WITHOUT_ODOR,))['stage_error'])
        pt = pd.concat(per, axis=1).mean(axis=1).rename('fall_sq').reset_index()
        tot = float(pt['fall_sq'].sum())
        pt['share'] = pt['fall_sq'] / tot if tot != 0 else np.nan
        rows.append(pt.assign(point=k, label=lab, reading='T_b'))
        mean_ch = float(np.mean(ch))
        se = max(float(np.std(ch, ddof=1)) / np.sqrt(len(ch)), 0.0)
        first = bool(-mean_ch > BAR and -mean_ch > SE_TIMES * se)
        aas = bool(first and -float(np.mean(ch_wo)) <= BAR)
        aa_share = float(pt.loc[pt['odor'] == WITHOUT_ODOR, 'share'].sum()) if tot != 0 else float('nan')
        summary[k] = dict(label=lab, change_T_b=mean_ch, se=se, change_T_b_without_aa=float(np.mean(ch_wo)),
                          first_clause=first, aas_alone=aas, aa_share_T_b=aa_share,
                          aa_share_S_a=float(p.loc[p['odor'] == WITHOUT_ODOR, 'share'].sum()),
                          change_S_a=float(np.sqrt(np.sum(ra ** 2)) - np.sqrt(np.sum(r0a ** 2))))
        log(f"E193 step 0 falls: {k} T_b {mean_ch:+.4f} (se {se:.4f}), without aa {np.mean(ch_wo):+.4f}; aa's share "
            f"{aa_share:.2f} on T, {summary[k]['aa_share_S_a']:.2f} where fitted; aa's alone {aas}")
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    out.attrs['summary'] = summary
    return out


def step0_points(log=print) -> pd.DataFrame:
    """Megamat's points on the three-panel loss (no simulation): J and B from E190's megamat reads and E192's panel
    reads at the family (P1, the eight wirings); each term and the loss on S against half a, on T against both halves
    and on the eight wirings, with the change from the family's; K (KC->APL) on megamat alone (no panel read; OPEN_POINTS
    'megamat_points_on_panels')."""
    fam = family_readings(log)
    rows = []
    for k, lab in MEGAMAT_POINTS.items():
        loaders = {PANEL: lambda w, lab=lab: e190_loader(lab, w),
                   V2: lambda w, lab=lab: e192_loader(lab, V2, w), APL16: lambda w, lab=lab: e192_loader(lab, APL16, w)}
        vals = {}
        for h in HALVES:
            v = values_by_term(loaders, lambda panel, w, lab=lab: f'E190:{M.read_tag(FAMILY, lab, PANEL, w)}'
                               if panel == PANEL else f'E192:{Q.read_tag(FAMILY, lab, panel, w)}', ALL_WIRINGS,
                               h) if k in ('J', 'B') else None
            if v is None:
                mv = {w: megamat_values(f'E190:{M.read_tag(FAMILY, lab, PANEL, w)}', e190_loader(lab, w), w, h)
                      for w in ALL_WIRINGS}
                if any(x is None for x in mv.values()):
                    vals = None
                    break
                vals[h] = {'megamat': mv, 'six': fam['vals'][h]['six'], 'apl16': fam['vals'][h]['apl16']}
                vals[h]['_panels'] = False
            else:
                vals[h] = dict(v, _panels=True)
        if vals is None:
            log(f'E193 step 0 points: {k} ({lab}) not on hand')
            continue
        panels_read = all(vals[h].pop('_panels') for h in HALVES)
        rd = readings_of(vals, fam['frames'])
        for nm in ('S_a_common', 'T_b', 'T_a', 'T_b_common', 'all8_b', 'all8_a'):
            if nm not in rd:
                continue
            for t in TERMS + ('loss',):
                if t != 'megamat' and not panels_read:
                    continue
                rows.append(dict(point=k, label=lab, reading=nm, term=t, value=rd[nm][t], family=fam[nm][t],
                                 change=rd[nm][t] - fam[nm][t], panels_read=panels_read))
        if panels_read:
            ch = [rd['per_wiring_b'][w]['loss'] - fam['per_wiring_b'][w]['loss'] for w in T_WIRINGS]
            rows.append(dict(point=k, label=lab, reading='T_b', term='loss_se', value=float(np.std(ch, ddof=1)
                                                                                           / np.sqrt(len(ch))),
                             family=np.nan, change=np.nan, panels_read=True))
        log(f"E193 step 0 points: {k} " + (f"loss S_a {rd['S_a_common']['loss']:.4f} (family "
                                           f"{fam['S_a_common']['loss']:.4f}), T_b {rd['T_b']['loss']:.4f} (family "
                                           f"{fam['T_b']['loss']:.4f})" if panels_read else
                                           f"megamat T_b {rd['T_b']['megamat']:.4f} (family "
                                           f"{fam['T_b']['megamat']:.4f}); no panel read"))
    return pd.DataFrame(rows)


def reader_check(log=print, wirings: Sequence[str] = ALL_WIRINGS) -> dict:
    """The panels' entries reader checked against E158's saved views (no simulation): the family's runs as E158 read
    them (its saved setting 'family', E152's loaders) read by `panel_views` against each half, against E158's view rows
    of its family cell (a31p4_k1_b1) at the half's own reading (validation2's sub name of the half; the APL16 somata's
    'p0a' / 'p0b'); the largest absolute difference over the strength entries (exact under 1e-9). Beside, whether those
    runs' spike counts are E171's starts' (the runs every read here holds to)."""
    from experiments import E158_calyx_released_panels as G
    out = dict(readings={}, same_as_e171={})
    name = G.FAMILY_CELL
    for panel in (V2, APL16):
        readings = (V2_READING,) if panel == V2 else APL16_READINGS
        runs = G.saved_runs('family', panel, list(wirings))
        for r in readings:
            p = G.views_path(r, name)
            if not p.exists():
                out['readings'][r] = dict(error=f'{p.name} not on hand')
                continue
            sv = pd.read_parquet(p)
            diffs, n = [], 0
            for w, run in runs.items():
                for h in HALVES:
                    hn = G.half_name(r, h)
                    row = sv[(sv['wiring'].astype(str) == w) & (sv['half'].astype(str) == hn)]
                    if not len(row):
                        continue
                    mine = panel_views(run, panel, w, h)[r]
                    for q in STRENGTH_PARTS:
                        cols = [c for c in row.columns if str(c).startswith(f'{q}:')]
                        theirs = pd.Series(row.iloc[0][cols].to_numpy(dtype=float),
                                           index=[H.odor_abbrev(str(c).split(':', 1)[1]) for c in cols])
                        d = (mine[q].reindex(theirs.index) - theirs).abs()
                        diffs.append(float(np.nanmax(d.to_numpy())) if d.notna().any() else np.inf)
                        n += 1
            worst = max(diffs) if diffs else None
            out['readings'][r] = dict(n_compared=n, max_abs_diff=worst, exact=bool(diffs and worst < 1e-9))
        for w, run in runs.items():
            try:
                st = M._e171().start_of(FAMILY, w, panel)[1]
                out['same_as_e171'][f'{panel}_{w}'] = bool(all(v == 0 for v in Q.counts_differ(
                    {c: run.conditions[c] for c in run.conditions}, st).values()))
            except (FileNotFoundError, ValueError, KeyError) as e:
                out['same_as_e171'][f'{panel}_{w}'] = f'{type(e).__name__}: {e}'
    errs, worst = {}, 0.0
    for panel in (V2, APL16):
        readings = (V2_READING,) if panel == V2 else APL16_READINGS
        for h in HALVES:
            E = panel_frame(panel, h)
            for w in wirings:
                v = panel_values('F', family_loader(panel, w), panel, w, h)
                per = M._e184().errors_of(E, M._e184().residuals(E, v))
                for r in readings:
                    theirs = float(G.gate_values(r, 'strength', h).loc[(name, w)])
                    errs[f'{r}_{h}_{w}'] = dict(mine=per[f'{r}_error'], e158=theirs)
                    worst = max(worst, abs(per[f'{r}_error'] - theirs))
    out['errors'] = dict(by_row=errs, max_abs_diff=worst, exact=bool(errs and worst < 1e-9))
    out['exact'] = bool(out['readings'] and all(v.get('exact') for v in out['readings'].values())
                        and out['errors']['exact'])
    log(f"E193 step 0 reader check: errors against E158's gate_values 'strength' max diff {worst:.2e}; {({r: (v.get('n_compared'), v.get('max_abs_diff')) for r, v in out['readings'].items()})}"
        f"; E158's family runs are E171's starts: {out['same_as_e171']}")
    return out


def part_step0(log=print, parts: Sequence[str] = ('reader', 'record', 'falls', 'points')) -> dict:
    """Step 0 (no simulation): the reader check (`reader_check`), of record (`step0_record`: the family's three-panel
    loss, its bar, every term on every half, the folds), megamat's falls odor by odor (step0_falls.csv) and megamat's
    points on the three-panel loss (step0_points.csv); step0.json the summary (merged with earlier parts)."""
    t0 = time.time()
    rec = dict(time=_now(), host=_host(), **_commits())
    if 'reader' in parts:
        rec['reader_check'] = reader_check(log)
    if 'record' in parts:
        rec['record'] = step0_record(log)
    if 'falls' in parts:
        fa = step0_falls(log)
        _write_csv(fa, 'step0_falls.csv')
        rec['falls'] = fa.attrs.get('summary')
    if 'points' in parts:
        pt = step0_points(log)
        _write_csv(pt, 'step0_points.csv')
        rec['points'] = pt[pt['term'].isin(['loss', 'loss_se'])].to_dict('records') if len(pt) else []
    rec['seconds'] = round(time.time() - t0, 1)
    old = _read_json(out_dir() / 'step0.json')
    _write_json(out_dir() / 'step0.json', dict(old, **rec))
    log(f'E193 step 0: {sorted(k for k in rec if k not in ("time", "host"))} in {rec["seconds"]:.0f} s')
    return rec


# ---------------------------------------------------------------------------
# piece 2: the three-panel cell maps, the fits, the folds, megamat's own fit, the permuted fits, the reads on T

PIECE2_ID = 'p2'
PIECE2_KEY = f'{M.AMENDMENT_PREFIX}{PIECE2_ID}'
FITS_FILE = 'fits.json'
PERM_TARGETS: Tuple[str, ...] = M.PERM_TARGETS            # ('pA', 'pB'): E184's two sets of ten of E136's permutations
FIT_PANELS: Tuple[str, ...] = (PANEL, APL16, V2)           # the inputs of a point read on S (the loss's three)
T_PANELS: Tuple[str, ...] = (PANEL, APL16, V2, MIXTURES)   # a point read on T
MEGAMAT_ONLY_CELL = 'Pbk'                                 # W: megamat's own fit of the two-site cell
W_FIT = 'W-Pbk'
FIT_WAVE: Dict[str, str] = {'true': 'F', 'perm': 'C', 'mega': 'W'}
PERM_STEPS = 1                                            # C: one step each (the entry's)
PIECE2_OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='three_panel_bar_value', point="the three-panel loss's bar",
         chosen="step 0's value (step0.json 'record' 'three_panel_bar': 0.0214, the SD over the family's eight wirings "
                "of its per-wiring loss against half b), copied into this amendment",
         why="the lock fixes the rule; step 0 wrote the number before any fit"),
    dict(id='point_values', point="a point's value on S",
         chosen=("each term's S mean views of its reads against half a (E158's N12 'common'), weighted as the family's "
                 "(E190's maps' form: the family's entry weights at S's mean views), each block over sqrt(3)"),
         why="E190's form on the three-panel loss"),
    dict(id='w_cell', point="'megamat's own fit of the two-site cell' (W)",
         chosen=("E190's form on megamat alone: the cell Pbk's megamat block unscaled (megamat's stage error), its "
                 "first step (ridge and free at three sizes on S, megamat: 24 reads) and its four folds on megamat at "
                 "the size accepted (16 reads); the folds megamat's E184 folds (the lock's folds on megamat's odors)"),
         why="the entry: 'its first step and its four folds on megamat'"),
    dict(id='perm_fits', point="'two permutations, one step each' (C)",
         chosen=("the fits to E184's two sets of ten of E136's permutations (E190's pA and pB), each panel's flies' "
                 "odor labels permuted by E136's permutations of its own odors (E158's permutations_of, the fly parts "
                 "permuted as E158's permute_parts; megamat E184's permuted references), the free candidate alone at "
                 "three sizes, one step (36 reads each, 72 in all), of the cell with the largest fall where fitted"),
         why="E190's control form; the entry's 72 reads are two fits of one candidate at three sizes"),
    dict(id='fold_size', point="the folds' size",
         chosen="the ridge's first step without the fold's odors at the size accepted at the fit's first step (1 if "
                "none was accepted), as E190's fold_rows; the share kept against the accepted first-step point",
         why="E190's"),
    dict(id='t_points', point="'its point of record ... The ridge's point is read too where it differs'",
         chosen=("E190's fit_points: the point of record (the lowest simulated loss on S, below the family's) and the "
                 "ridge's (its lowest at step 1); each on T on megamat, the APL16 input, validation2 and the mixtures, "
                 "and on S on the mixtures (20 reads a point)"),
         why="E190's points"),
)


def fits_path() -> Path:
    return out_dir() / FITS_FILE


def load_fits() -> dict:
    """fits.json ({'fits': {fid: record}, 'order': [...]}), empty before the first advance."""
    fresh(out_dir())
    f = _read_json(fits_path())
    return f if f.get('fits') is not None else dict(fits={}, order=[])


def point_label(fid: str, k: int, cand: str, m: float) -> str:
    return M._name(f'E193f-{fid}-s{int(k)}-{cand}-x{M.mult_label(m)}')


def fold_label(fid: str, i: int, m: float) -> str:
    return M._name(f'E193d-{fid}-f{int(i)}-x{M.mult_label(m)}')


def cell_terms(fit_or_cell) -> Tuple[str, ...]:
    """The terms a fit's (or a cell key's) loss holds: W megamat's alone, every other fit the three."""
    f = fit_or_cell if isinstance(fit_or_cell, str) else fit_or_cell.get('fit', '')
    return ('megamat',) if str(f).startswith('W') else TERMS


# ---------------------------------------------------------------------------
# the family on S against half a, and the panels' permuted references

def family_s(term: str, half: str = 'a') -> dict:
    """The family's S mean views of a term against a half, its frame and its entry weights at them (E184's
    `entry_weights`: the weights every point's residuals take, E190's maps' form)."""
    key = ('family_s', term, half)
    if key in _C:
        return _C[key]
    E184 = M._e184()
    if term == 'megamat':
        E = megamat_frame(half)
        per = {w: (E.frame[w].to_numpy(dtype=float) if w in E.frame.columns else
                   megamat_values('F', family_megamat_loader(w), w, half)) for w in S_WIRINGS}
    else:
        panel = TERM_PANEL[term]
        E = panel_frame(panel, half)
        per = {w: panel_values('F', family_loader(panel, w), panel, w, half) for w in S_WIRINGS}
    v0 = mean_view(per, S_WIRINGS)
    _C[key] = dict(E=E, v0=v0, w0=E184.entry_weights(E, v0), per=per)
    return _C[key]


def panel_perm_means(reading: str, half: str = 'a') -> Dict[int, np.ndarray]:
    """A held-out reading's half's means under each of E136's 20 permutations of its odors (E158's `permutations_of`;
    the flies' parts' odor labels permuted as E158's `permute_parts`), aligned to `panel_reference(reading, half)`."""
    from experiments import E152_odor_sampling as P
    from experiments import E158_calyx_released_panels as G
    key = ('perm_means', reading, half)
    if key in _C:
        return _C[key]
    ref = panel_reference(reading, half)
    fp = fly_parts(reading)
    odors = [H.odor_abbrev(str(o)) for o in P.reading_odors(reading)]
    idx = list(half_indices(reading, half))
    out = {}
    for k, perm in enumerate(G.permutations_of(reading)):
        pm = {H.odor_abbrev(str(a)): H.odor_abbrev(str(b)) for a, b in perm.items()}
        pp = G.permute_parts(fp, pm)
        vals = []
        for q in STRENGTH_PARTS:
            A = P.restrict(pp[q], q, odors, 'own')
            w = np.zeros(A.shape[0])
            w[idx] = 1.0 / len(idx)
            Av = A.to_numpy(dtype=float)
            fin = np.isfinite(Av)
            with np.errstate(invalid='ignore', divide='ignore'):
                mu = pd.Series((w @ np.where(fin, Av, 0.0)) / (w @ fin.astype(float)), index=A.columns)
            ents = list(ref.index.get_level_values('entry')[ref.index.get_level_values('part') == q])
            vals.extend(mu.reindex(ents).to_numpy(dtype=float).tolist())
        out[k] = np.asarray(vals, dtype=float)
    _C[key] = out
    return out


def term_perm_means(term: str) -> Dict[int, np.ndarray]:
    """A term's 20 permuted means against half a (megamat E184's base frame's; a panel its readings' joined)."""
    if term == 'megamat':
        return dict(megamat_frame('a').perm_means)
    readings = TERM_READINGS[term]
    per = [panel_perm_means(r) for r in readings]
    return {k: np.concatenate([p[k] for p in per]) for k in per[0]}


# ---------------------------------------------------------------------------
# the cell maps

def panel_site_map(site: str, panel: str, allow_missing: bool = False) -> Tuple[np.ndarray, Dict[str, str], List[str]]:
    """A site's map on a panel's term against half a (E190's `site_map` form): each free glomerulus's column the mean
    over the hemibrain wiring and M1 of (its map read's entries less the family's on that wiring) per unit log-gain,
    times the family's entry weights at S's mean views; a failed hold sets the column to 0 (`excluded`). Returns (A,
    excluded, the missing tags)."""
    term = 'six' if panel == V2 else 'apl16'
    fs = family_s(term)
    E = fs['E']
    held_of = reads_held()
    free = M.free_glomeruli()
    A = np.zeros((len(E.frame), len(free)))
    excluded: Dict[str, str] = {}
    missing: List[str] = []
    for j, g in enumerate(free):
        cols = []
        for w in MAP_WIRINGS:
            tag = read_tag(FAMILY, map_label(site, g), panel, w)
            if tag not in held_of:
                missing.append(tag)
                continue
            if not held_of[tag]:
                excluded[g] = f'a failed hold on {w}'
                break
            v = panel_values(tag, _loader_of(tag), panel, w, 'a')
            base = panel_values('F', family_loader(panel, w), panel, w, 'a')
            cols.append((v - base) / np.log(MAP_DOSE))
        if g in excluded:
            continue
        if not cols:
            excluded[g] = 'not read'
            continue
        C = np.array(cols)
        fin = np.isfinite(C)
        col = np.where(fin.any(axis=0), np.where(fin, C, 0.0).sum(axis=0) / np.maximum(fin.sum(axis=0), 1), 0.0)
        A[:, j] = fs['w0'] * col
    if missing and not allow_missing:
        raise RuntimeError(f'{len(missing)} map reads of {site} on {panel} are missing, e.g. {missing[:3]}')
    return A, excluded, missing


def maps_ready(cell: str) -> bool:
    """Whether every map read of a cell's sites is done (the megamat maps are on hand)."""
    done = set(reads_table()['tag'].astype(str))
    tags = [r['tag'] for r in map_rows(write=False) if r['site'] in CELLS[cell]]
    return bool(tags) and all(t in done for t in tags)


def cell_map(cell: str, terms: Sequence[str] = TERMS, lock: Optional[Mapping] = None, perms: bool = True):
    """A cell's linearization on the loss of `terms` at the family (E190's CellMap): the megamat block E190's
    `site_map` of each site (E184's map at APL->bouton, E190's at KC->APL; the family's residuals of S's mean views
    against half a), the panels' blocks `panel_site_map` (validation2's six; the APL16 somata with APL on and off), each
    block over sqrt(len(terms)) so that the norm of r0 + A x is E158's joint loss (megamat's stage error for W's
    megamat alone); with `perms`, the family's residuals against each of the 20 permuted references beside."""
    E184 = M._e184()
    free = M.free_glomeruli()
    sites = CELLS[cell]
    sc = 1.0 / np.sqrt(len(terms))
    blocks_A, blocks_r0, odors, stage, excluded = [], [], [], [], {}
    perm = {k: [] for k in range(M._e136().N_PERMS)} if perms else {}
    for t in terms:
        fs = family_s(t)
        E = fs['E']
        if t == 'megamat':
            maps = {s: M.site_map(s)[0] for s in sites}
            A = np.hstack([maps[s].A for s in sites])
            r0 = maps[sites[0]].r0
            excluded.update({f'megamat {s}:{g}': why for s in sites for g, why in maps[s].excluded.items()})
        else:
            parts = [panel_site_map(s, TERM_PANEL[t]) for s in sites]
            A = np.hstack([p[0] for p in parts])
            excluded.update({f'{t} {s}:{g}': why for s, p in zip(sites, parts) for g, why in p[1].items()})
            r0 = E184.residuals(E, fs['v0'], weights=fs['w0'])
        blocks_A.append(sc * A)
        blocks_r0.append(sc * r0)
        odors += E.odors_of()
        stage += list(E.frame.index.get_level_values('stage'))
        if perms:
            pmeans = term_perm_means(t)
            for k in perm:
                m = pmeans[k]
                perm[k].append(sc * E184.residuals(E, fs['v0'], mean=m, weights=E184.entry_weights(E, fs['v0'], m)))
    names = [f'{s}:{g}' for s in sites for g in free]
    T = np.hstack([M.site_block(s, free) for s in sites])
    return M.CellMap(cell=cell, context=FAMILY, names=names, to_gains=T, A=np.vstack(blocks_A),
                     r0=np.concatenate(blocks_r0), r0_perm={k: np.concatenate(v) for k, v in perm.items()},
                     odors=list(odors), stage=np.asarray(stage),
                     stages=tuple(r for t in terms for r in TERM_READINGS[t]), excluded=excluded)


# ---------------------------------------------------------------------------
# a point's values and residuals

def point_values(label: str, wirings: Sequence[str] = S_WIRINGS, half: str = 'a', terms: Sequence[str] = TERMS,
                 context: str = FAMILY) -> Optional[dict]:
    """A point's mean views per term over `wirings` against a half, from its reads (None while one is not done;
    RuntimeError for a done read that does not load): {'v': {term: values}, 'per_wiring': {term: {wiring: values}},
    'held': every hold met}."""
    held_of = reads_held()
    v, per, held = {}, {}, []
    for t in terms:
        panel = TERM_PANEL[t]
        per[t] = {}
        for w in wirings:
            tag = read_tag(context, label, panel, w)
            if tag not in held_of:
                return None
            held.append(held_of[tag])
            vals = (megamat_values(tag, _loader_of(tag), w, half) if panel == PANEL else
                    panel_values(tag, _loader_of(tag), panel, w, half))
            per[t][w] = vals
        v[t] = mean_view(per[t], wirings)
    return dict(v=v, per_wiring=per, held=bool(all(held)))


def _loader_of(tag: str):
    """A done read's run loader (RuntimeError for one that does not load: NFS, try again later)."""
    def ld():
        run = load_run(tag)
        if run is None:
            raise RuntimeError(f'{tag} is done in the reads but does not load (NFS: try again later)')
        return run
    return ld


def reads_held() -> Dict[str, bool]:
    """Every done read's tag and whether its hold met both rates (neither factor at its bound, as E184's `hold_ok`
    reads the run's record), from the reads' rows."""
    rt = reads_table()
    if not len(rt):
        return {}
    def flag(x):
        return str(x).lower() in ('true', '1', '1.0')
    return {str(r['tag']): not (flag(r.get('at_bound_thr')) or flag(r.get('at_bound_apl')))
            for r in rt.to_dict('records')}


def point_residuals(CM, v: Mapping[str, np.ndarray], target: str, terms: Sequence[str] = TERMS) -> np.ndarray:
    """A point's residuals against a fit's flies (targets x entries), each term weighted as the family's and over
    sqrt(len(terms)) (the cell map's form)."""
    E184 = M._e184()
    sc = 1.0 / np.sqrt(len(terms))
    if target == 'true':
        return np.atleast_2d(np.concatenate([sc * E184.residuals(family_s(t)['E'], v[t], weights=family_s(t)['w0'])
                                             for t in terms]))
    idx = E184.PERM_SETS[PERM_TARGETS.index(target)]
    out = []
    for i in idx:
        parts = []
        for t in terms:
            fs, m = family_s(t), term_perm_means(t)[i]
            parts.append(sc * E184.residuals(fs['E'], v[t], mean=m, weights=E184.entry_weights(fs['E'], fs['v0'], m)))
        out.append(np.concatenate(parts))
    return np.array(out)


# ---------------------------------------------------------------------------
# the fits (E190's state machine on the three-panel loss)

def point_rows(fit: Mapping, CM, label: str, x: np.ndarray, wave: str, wirings: Sequence[str],
               panels: Sequence[str], half: str = 'fit', **kw) -> List[dict]:
    """A point's profile files (one a site, '<label>-<site>', its gains by glomerulus) and its reads on `wirings` and
    `panels`, in the family."""
    gains = CM.to_gains @ np.asarray(x, dtype=float)
    profs = {}
    for site, sc in M.gains_by_site(gains).items():
        if site not in CELLS[fit['cell']]:
            continue
        name = f'{label}-{site}'
        _, sha = write_profile(name, site, sc)
        profs[site] = [name, sha]
    pj = json.dumps(profs)
    kind = kw.pop('kind', 'point')
    return [_row(wave, kind, FAMILY, label, p, w, cell=fit['cell'], fit=fit['fit'], half=half, profiles=pj, **kw)
            for p in panels for w in wirings]


def new_fit(fid: str, cell: str, kind: str, target: str, CM, drop_odors: Sequence[str] = ()) -> dict:
    """A fit's record at the family: no step yet (E190's `new_fit`)."""
    return dict(M.new_fit(fid, cell, kind, target, CM, drop_odors), terms=list(cell_terms(fid)))


def list_step(fit: dict, CM, A: np.ndarray, R_cur: np.ndarray, scale_of=None) -> List[dict]:
    """Solves the fit's next step at its current point (E190's `solve_candidates` and `candidate_points`: ridge and free
    at three sizes; a permuted fit the free one alone) and returns its reads on S on the fit's inputs; the step's record
    goes into `fit` (E190's `list_step`)."""
    k = int(fit['k']) + 1
    x_cur = np.asarray(fit['x'], dtype=float)
    cands = M.solve_candidates(CM, x_cur, R_cur, A, fit['kind'] if fit['kind'] == 'perm' else 'true',
                               fit.get('drop_odors') or (), scale_of)
    pts = M.candidate_points(CM, x_cur, cands)
    step = dict(k=k, x_from=list(map(float, x_cur)), listed=_now(), candidates={}, labels={})
    panels = FIT_PANELS if tuple(fit.get('terms') or TERMS) == TERMS else (PANEL,)
    rows = []
    for c, by in pts.items():
        step['candidates'][c] = {kk: (list(map(float, v)) if isinstance(v, np.ndarray) else _js(v))
                                 for kk, v in cands[c].items()}
        step['labels'][c] = {}
        for m, x in by.items():
            lab = point_label(fit['fit'], k, c, m)
            step['labels'][c][M.mult_label(m)] = dict(label=lab, size=m, x=list(map(float, x)))
            rows += point_rows(fit, CM, lab, x, FIT_WAVE[fit['kind']], S_WIRINGS, panels, stepno=str(k),
                               candidate=c, size=str(m))
    fit['steps'].append(step)
    fit['k'] = k
    fit['status'] = 'stepping'
    return rows


def _values_of(fit: Mapping):
    terms = tuple(fit.get('terms') or TERMS)
    cache: Dict[str, dict] = {}

    def values_of(label: str) -> dict:
        if label not in cache:
            v = point_values(label, terms=terms)
            if v is None:
                raise RuntimeError(f'{label}: its S reads are not all done')
            cache[label] = v
        return cache[label]
    return values_of


def fit_maps(fit: Mapping, CM, values_of) -> np.ndarray:
    """A fit's map after its secant updates, replayed from its accepted points (E190's `fit_maps`)."""
    terms = tuple(fit.get('terms') or TERMS)
    A = CM.A.copy()
    R = M.target_r0(CM, fit['target'])
    for s in fit.get('secant') or []:
        Rn = point_residuals(CM, values_of(s['label'])['v'], fit['target'], terms)
        A = M.apply_secant(A, np.asarray(s['dx']), (Rn - np.atleast_2d(R)).mean(axis=0))
        R = Rn
    return A


def advance_fit(fit: dict, CM, log=print) -> List[dict]:
    """One fit's advance: decides its current step once its reads are in (E190's `decide_step` with this experiment's
    residuals; a permuted fit ends after PERM_STEPS), then lists its next step. Returns the reads to list."""
    terms = tuple(fit.get('terms') or TERMS)
    values_of = _values_of(fit)
    rows: List[dict] = []
    if fit['status'] == 'stepping':
        st = fit['steps'][-1]
        vals = {}
        for p in M.step_labels(st):
            v = point_values(p['label'], terms=terms)
            if v is None:
                return []
            vals[p['label']] = v
        A = fit_maps(fit, CM, values_of)
        _, _, why = M.decide_step(fit, CM, A, None, vals, None,
                                  residuals_of=lambda CM_, v, target: point_residuals(CM_, v, target, terms))
        if fit['kind'] == 'perm' and fit['status'] != 'ended' and int(fit['k']) >= PERM_STEPS:
            fit.update(status='ended', ended=f'{PERM_STEPS} step (the entry\'s)')
            why += f'; ended at {PERM_STEPS} step'
        if fit['kind'] == 'mega' and fit['status'] != 'ended':
            fit.update(status='ended', ended='its first step (the entry\'s)')
            why += '; ended at its first step'
        log(f"E193 advance {fit['fit']} step {st['k']}: losses "
            f"{ {k: round(v, 4) for k, v in st['losses'].items()} }; {why}")
    if fit['status'] in ('new', 'ready'):
        A = fit_maps(fit, CM, values_of)
        R = np.asarray(fit['R'], dtype=float) if 'R' in fit else M.target_r0(CM, fit['target'])
        rows += list_step(fit, CM, A, R)
        log(f"E193 advance {fit['fit']}: step {fit['k']} listed ({len(rows)} reads)")
    return rows


def falls_where_fitted(fit: Mapping, bar: float) -> Optional[bool]:
    """'Falls where fitted': the fit's lowest loss on S under the family's by more than `bar` (pure; None while it
    steps)."""
    if fit.get('status') != 'ended':
        return None
    pts = M.fit_points(fit)
    if 'record' not in pts:
        return False
    return bool(float(fit['loss0']) - float(pts['record']['loss']) > float(bar))


# ---------------------------------------------------------------------------
# the folds and the reads on T

def fold_rows(fit: Mapping, CM, folds_: Sequence[Sequence[str]]) -> List[dict]:
    """A fit's four odor folds (E190's `fold_rows`): the ridge's first step solved on the map at the family without each
    fold's odors' entries (an odor left out of every panel that has it), at the size accepted at the fit's first step,
    on S on the fit's inputs."""
    s1 = fit['steps'][0]
    acc = s1.get('accepted')
    size = next((v['size'] for c in s1['labels'].values() for v in c.values() if v['label'] == acc), 1.0)
    panels = FIT_PANELS if tuple(fit.get('terms') or TERMS) == TERMS else (PANEL,)
    wave = 'W' if fit['kind'] == 'mega' else 'O'
    rows = []
    for i, fo in enumerate(folds_):
        cands = M.solve_candidates(CM, np.zeros(CM.k), M.target_r0(CM, 'true'), CM.A, 'true', drop_odors=fo)
        x = M.clip_box(CM, float(size) * np.asarray(cands['ridge']['step'], dtype=float))
        rows += point_rows(fit, CM, fold_label(fit['fit'], i, size), x, wave, S_WIRINGS, panels, kind='fold',
                           candidate='ridge', size=str(size), fold=str(i), point=f'fold{i}')
    return rows


def fold_keep(CM, folds_: Sequence[Sequence[str]], fold_v: Mapping[int, Mapping[str, np.ndarray]],
              step1_v: Mapping[str, np.ndarray], terms: Sequence[str] = TERMS) -> dict:
    """'Holds on odors left out' (pure on the values; E190's `fold_keep` on the three-panel loss): the folds' pooled fall
    on their own odors' entries against the fit's first step's simulated fall on the same entries (at least half)."""
    r0 = CM.r0
    held_all = np.zeros(len(r0), dtype=bool)
    pooled = np.zeros(len(r0))
    for i, fo in enumerate(folds_):
        held = ~M._rows(CM, fo)
        r = point_residuals(CM, fold_v[i], 'true', terms)[0]
        pooled[held] = r[held]
        held_all |= held
    r1 = point_residuals(CM, step1_v, 'true', terms)[0]
    l0 = float(np.sqrt(np.sum(r0[held_all] ** 2)))
    lf = float(np.sqrt(np.sum(pooled[held_all] ** 2)))
    l1 = float(np.sqrt(np.sum(r1[held_all] ** 2)))
    keep = (l0 - lf) / (l0 - l1) if (l0 - l1) > 0 else float('nan')
    return dict(loss0=l0, loss_folds=lf, loss_step1=l1, fall_folds=l0 - lf, fall_step1=l0 - l1, keep_share=keep,
                holds=bool(keep >= 0.5) if np.isfinite(keep) else None)


def t_rows(fit: Mapping, CM, label: str, x: np.ndarray, role: str) -> List[dict]:
    """A point's 20 reads on T (megamat, the APL16 input, validation2, the mixtures) and on S (the mixtures)."""
    return (point_rows(fit, CM, label, x, 'T', T_WIRINGS, T_PANELS, half='held', kind='onT', point=role) +
            point_rows(fit, CM, label, x, 'T', S_WIRINGS, (MIXTURES,), half='fit', kind='onT', point=role))


def _label_x(fit: Mapping, label: str) -> np.ndarray:
    for st in fit.get('steps') or []:
        for p in M.step_labels(st):
            if p['label'] == label:
                return np.asarray(p['x'], dtype=float)
    raise KeyError(label)


def three_panel_bar(lock: Mapping) -> float:
    """The three-panel loss's bar in piece 2's amendment (step 0's value)."""
    return float(lock[PIECE2_KEY]['three_panel_bar'])


# ---------------------------------------------------------------------------
# the advance

ADVANCE_LOCK = 'advance.lock'
ADVANCE_STALE_S = 4 * 3600


class _Guard:
    """One advance (or score) at a time over every host (E190's `advance_guard`)."""

    def __enter__(self):
        d = out_dir() / ADVANCE_LOCK
        try:
            d.mkdir()
        except FileExistsError:
            age = time.time() - d.stat().st_mtime
            if age < ADVANCE_STALE_S:
                raise RuntimeError(f'{d} is held ({age / 60:.0f} min old): another advance or score runs')
            (d / 'holder.json').unlink(missing_ok=True)
            d.rmdir()
            d.mkdir()
        _write_json(d / 'holder.json', dict(host=_host(), pid=os.getpid(), time=_now()))
        self.d = d
        return self

    def __exit__(self, *exc):
        (self.d / 'holder.json').unlink(missing_ok=True)
        self.d.rmdir()
        return False


def _cell_of_largest_fall(fits: Mapping, bar: float) -> Optional[str]:
    """The cell whose true fit falls furthest where fitted (C's cell), once every true fit has ended; None otherwise or
    when none falls beyond the bar."""
    tf = [fits['fits'].get(c) for c in CELLS]
    if any(f is None or f.get('status') != 'ended' for f in tf):
        return None
    falls = {f['cell']: float(f['loss0']) - float(M.fit_points(f).get('record', {}).get('loss', f['loss0']))
             for f in tf}
    best = max(falls, key=lambda c: (falls[c], c))
    return best if falls[best] > bar else None


def _advance(lock: Mapping, log=print) -> dict:
    """The advance's body (no simulation): starts the true fits of the cells whose maps are in, and W's (megamat's maps
    are on hand);
    decides and lists every fit's steps; once a fit's first step is decided, its folds; once a true fit ends falling
    where fitted, its points on T; once every true fit has ended, the permuted fits of the cell with the largest fall."""
    part_plan(log)
    fits = load_fits()
    bar = three_panel_bar(lock)
    fl = [list(f) for f in lock['folds']['folds']]
    maps: Dict[str, object] = {}
    started, rows = [], []

    def cmap(cell, terms):
        key = (cell, tuple(terms))
        if key not in maps:
            maps[key] = cell_map(cell, terms, lock)
        return maps[key]
    for cell in CELLS:
        if cell not in fits['fits'] and maps_ready(cell):
            fits['fits'][cell] = new_fit(cell, cell, 'true', 'true', cmap(cell, TERMS))
            fits['order'].append(cell)
            started.append(cell)
    if W_FIT not in fits['fits']:
        fits['fits'][W_FIT] = new_fit(W_FIT, MEGAMAT_ONLY_CELL, 'mega', 'true', cmap(MEGAMAT_ONLY_CELL, ('megamat',)))
        fits['order'].append(W_FIT)
        started.append(W_FIT)
    pc = _cell_of_largest_fall(fits, bar)
    if pc is not None:
        for tg in PERM_TARGETS:
            fid = f'{pc}-{tg}'
            if fid not in fits['fits']:
                fits['fits'][fid] = new_fit(fid, pc, 'perm', tg, cmap(pc, TERMS))
                fits['order'].append(fid)
                started.append(fid)
    for fid in list(fits['order']):
        fit = fits['fits'][fid]
        CM = cmap(fit['cell'], tuple(fit.get('terms') or TERMS))
        rows += advance_fit(fit, CM, log)
        s1 = (fit.get('steps') or [{}])[0]
        if fit['kind'] in ('true', 'mega') and 'decided' in s1 and not fit.get('folds_listed'):
            mega_fl = [[o for o in f if o in set(M._megamat_odors())] for f in fl]
            rows += fold_rows(fit, CM, fl if fit['kind'] == 'true' else mega_fl)
            fit['folds_listed'] = _now()
        if fit['kind'] == 'true' and falls_where_fitted(fit, bar) and not fit.get('t_listed'):
            pts = M.fit_points(fit)
            seen = set()
            for role in ('record', 'ridge'):
                if role in pts and pts[role]['label'] not in seen:
                    seen.add(pts[role]['label'])
                    rows += t_rows(fit, CM, pts[role]['label'], _label_x(fit, pts[role]['label']), role)
            fit['t_listed'] = dict(time=_now(), labels=sorted(seen))
    append_reads(rows)
    fits.update(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
    _write_json(fits_path(), fits)
    log(f"E193 advance: started {started}; {len(rows)} reads listed; "
        f"{ {f: fits['fits'][f]['status'] for f in fits['order']} }")
    return dict(started=started, listed=len(rows))


def part_advance(log=print) -> dict:
    """The advance (no simulation; one process at a time, under the committed lock with piece 2's amendment and an
    exact part I): see `_advance`. Writes fits.json and the read list."""
    lock = require_lock()
    if PIECE2_KEY not in lock:
        raise RuntimeError("piece 2's amendment is not in the lock (--part amend-p2, commit it, --part copy-lock)")
    if identity_state(lock) != 'exact':
        raise RuntimeError(f'part I is {identity_state(lock)}: nothing is advanced')
    with _Guard():
        return _advance(lock, log)


# ---------------------------------------------------------------------------
# piece 2's amendment

def piece2_amendment() -> dict:
    """Piece 2's amendment: the three-panel loss's bar (step 0's value), the open points piece 2 decides, and the code's
    constants for the fits (FIT_PANELS, T_PANELS, PERM_TARGETS, PERM_STEPS, W's cell)."""
    s0 = _read_json(out_dir() / 'step0.json')
    bar = ((s0.get('record') or {}).get('three_panel_bar'))
    if bar is None:
        raise RuntimeError("step 0's record is not written (--part step0)")
    return dict(id=PIECE2_ID, three_panel_bar=float(bar), step0_sha256=_sha256_file(out_dir() / 'step0.json'),
                fit_panels=list(FIT_PANELS), t_panels=list(T_PANELS), perm_targets=list(PERM_TARGETS),
                perm_sets=[list(s) for s in M._e184().PERM_SETS], perm_steps=PERM_STEPS,
                w=dict(fit=W_FIT, cell=MEGAMAT_ONLY_CELL), open_points=list(PIECE2_OPEN_POINTS))


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the committed lock (E190's `amended_lock`) to experiments/E193_lock.json alone: commit
    it, then `copy_lock` (E192's protocol)."""
    old_text = LOCK_COPY.read_text()
    rec = M.amended_lock(json.loads(old_text), amendment, _sha256_file(LOCK_COPY))
    text = json.dumps(_js(rec), indent=1) + '\n'
    if not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    return rec


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json, refused unless committed and the shared copy is the same or
    the lock before it (E192's `copy_lock`)."""
    from kcq import stage_readings as R
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    fresh(out_dir())
    if lock_path().exists():
        cur = lock_path().read_text()
        if cur == mine:
            return _sha256_file(lock_path())
        if not M.amended_from(mine, cur):
            raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended: not copied')
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(mine)
    os.replace(tmp, lock_path())
    return _sha256_file(lock_path())


# ---------------------------------------------------------------------------
# piece 2b: the score and the gated reads (amendment p2b)

PIECE2B_ID = 'p2b'
PIECE2B_KEY = f'{M.AMENDMENT_PREFIX}{PIECE2B_ID}'
GATES_FILE = 'gates.json'
SCORE_FILE = 'score.json'
FITTED_NAME = Q.FITTED_NAME                               # 'A1-base': the fitted model's own runs (E192's loader)
GATE_ORDER: Tuple[str, ...] = ('label_draws', 'fitted_model', 'part_g_panels')
GATE_CONTEXT: Dict[str, str] = {'label_draws': FAMILY, 'fitted_model': FITTED, 'part_g_panels': G_CONTEXT}
DRAW_PANELS: Tuple[str, ...] = FIT_PANELS                 # the three inputs of the loss, on T
FITTED_PANELS: Tuple[str, ...] = (PANEL, APL16, V2, MIXTURES)
G_PANELS: Tuple[str, ...] = (APL16, V2, MIXTURES)
GATE_PANELS: Dict[str, Tuple[str, ...]] = {'label_draws': DRAW_PANELS, 'fitted_model': FITTED_PANELS,
                                           'part_g_panels': G_PANELS}
GATE_WIRINGS: Dict[str, Tuple[str, ...]] = {'label_draws': T_WIRINGS, 'fitted_model': ALL_WIRINGS,
                                            'part_g_panels': ALL_WIRINGS}
GATE_MAX_POINTS = 2
GATE_ROW_KEYS: Tuple[str, ...] = ('context', 'label', 'panel', 'wiring', 'profiles')
HOLDS_SHARE = 0.5
SHARE_RISE = 0.25
MEGAMAT_OWN_FALL: Dict[str, float] = {'Pb': 0.042, 'Pk': 0.026}
PAYS_SHARE = 0.5
TERM_BARS: Dict[str, float] = {'six': PANEL_BARS['validation2'], 'apl16/on': PANEL_BARS['apl16 somata, APL on'],
                               'apl16/off': PANEL_BARS['apl16 somata, APL off']}
TERM_KEYS: Dict[str, str] = {'six': 'six', 'apl16/on': 'apl16:apl16/on_error', 'apl16/off': 'apl16:apl16/off_error'}
CMIX_KEY = 'mixtures/cmix/on'
CMIX_BAR = PANEL_BARS['mixtures (control)']
STRENGTH_COST = "strength at another view's cost"
SETS_IJ: Tuple[str, ...] = ('i', 'j')

GATE_RULES: Dict[str, str] = {
    'label_draws': (
        "decided once, when every true fit (Pb, Pk, Pbk) has ended and every point of a fit that falls where fitted "
        "is read on T: of those points (record and ridge), the ones whose cell holds on odors left out (the share kept "
        "at least 0.5), one a cell, at most two, the lowest change of the three-panel loss on T against half b first; "
        "each point's five label draws (E190's label_draws of its 180 gains: one permutation of the free glomeruli at "
        "every site, seeds from 2026121701, kept within +-0.25) on T on the megamat, APL16 and validation2 inputs (60 "
        "a point, 120 at most)"),
    'fitted_model': (
        "decided once, when every true fit has ended and every point of a fit that falls where fitted is read on T: "
        "the points that hold on T (a near-tie included: the gate reads the class, the letters its firm version), one "
        "a cell, at most two, the lowest change on T against half b first; each point at the fitted model (context "
        "A1) on megamat (E190's hold_and_run in A1) and on the APL16, validation2 and mixture inputs (E192's "
        "hold_and_run_fitted_panel from E136's saved A1 run, under E192's amendment a1's three identities) on the "
        "eight wirings (32 a point, 64 at most)"),
    'part_g_panels': (
        "decided once part G's classes are read: if the gain at the claws at breadth weighting 0.5 falls on S against "
        "both halves (E191's 'falls': its change from its base, Fk0p5 with linear APL, by E136's reading on S's four "
        "wirings against half a and against half b, each beyond 0.020 and twice its standard error, both falling) and "
        "E139's class on the eight wirings (E191's guard_record against the family; E193's reads on S, E192's D1 "
        "reads on T) is read and is not \"strength at another view's cost\": the arm and its base on the APL16, "
        "validation2 and mixture inputs on the eight wirings (48), through E191's hold_and_run_arm from the family's "
        "start"),
}

CLASS_READINGS: Dict[str, str] = {
    'falls_where_fitted': ("a point's fall where fitted (its fit's loss at the family less the point's, the fit's "
                           "weighted three-panel loss of S's mean views against half a) above the three-panel bar "
                           "(amendment p2); no standard error, so no near-tie"),
    'holds_on_T': ("the three-panel loss of each T wiring's own views (E184's own entry weights) against half b and "
                   "against half a, less the family's on the same wiring and half; the mean over T's four wirings "
                   "lower by more than the bar and twice its standard error (SD over 2), on both halves"),
    'holds_on_odors_left_out': ("E190's fold_keep on the three-panel loss (W on megamat's stage error): the folds' "
                                "pooled fall on their own odors' entries over the accepted step-1 point's fall on "
                                "those entries, at least 0.5; None when step 1 accepted no point"),
    'share_rises': ("the cell's share kept above megamat's own fit's at the cell by more than 0.25 (Pb -0.34, Pk 0.32, "
                    "Pbk W's share); None while either is unread"),
    'megamat_improves': ("E189's fall_class of megamat's stage error (E136's reading, E190's t_classes) on T against "
                         "half b and half a, each confirmed (below -0.020 and twice its standard error); E189's "
                         "eight_classes (E139's class on the eight wirings against all the flies, megamat alone) "
                         "'improves'; no megamat stage's mean change on the eight wirings above E190's STAGE_BARS"),
    'no_term_pays': ("on T against half b by this experiment's reading (the loss's terms, each wiring's own views): "
                     "validation2's six's error no worse than 0.038, the APL16 somata's with APL on no worse than 0.051 "
                     "and with APL off no worse than 0.090; the control mixtures on the eight wirings (E136's "
                     "score_panels, E192's panel_changes) no worse than 0.027; every band kept (no realism flag on the "
                     "point's APL16 reads); E192's panel classes on the eight wirings (every key) beside"),
    'megamat_pays': ("at Pb and Pk: megamat's fall on T against half b (E136's reading) at the cell's point under half "
                     "of megamat's own fit's (0.042, 0.026)"),
    'by_glomerulus': ("E190's 'specific' (E188's strength rule) on the three-panel loss on T against half b: the "
                      "point's loss below a draw's by more than the three-panel bar (per-wiring differences, their "
                      "mean), beyond at least four of the five draws"),
    'beyond_permuted': ("C's fits have no reads on T (the entry's 72), so it is read where fitted: the point's fall "
                        "where fitted beyond each permuted fit's fall where fitted (its loss at the family less its "
                        "loss, against its permuted flies) by more than the bar; for C's cell only; 'the permuted "
                        "flies fitted as far' beside"),
    'aas_alone': ("E184's: megamat's stage error on T against half b falls beyond 0.020 and twice its standard error, "
                  "and by no more than 0.020 with aa's entries left out; read for megamat's fits of record (step 0) "
                  "and, beside, for every point on its megamat term"),
    'part_g': ("E191's 'falls' on S against both halves (gate 'part_g_panels'); 'inside the guard' E139's class on "
               "the eight wirings 'improves' (guard_record against the family); 'keeps the panels' E192's "
               "panel_classes of the arm against its base on the eight wirings, firm"),
    'near_tie': ("a class with a margin and a standard error (holds on T, megamat improves, no term pays, megamat "
                 "pays, by glomerulus, part G's falls) whose margin is inside twice its standard error: named in "
                 "near_ties; the letters read the firm version (None where a near-tie decides)"),
}

LETTER_RULES: Dict[str, str] = {
    'first': ("the first of (z), (a), (b), (c), (d) that is true, once every letter before it is false; None (with "
              "the letter that waits) otherwise"),
    'z': 'part I failed',
    'a': "a point that holds on T (firm) whose cell holds on odors left out",
    'b': ("a point that falls where fitted and holds on T (firm), and every such point's cell does not hold on odors "
          "left out"),
    'c': ("a true fit falls where fitted, and every point of the falling fits read on T does not hold on T (firm)"),
    'd': 'every true fit has ended and none falls where fitted',
    'e': 'a cell whose share rises with the odors',
    'f': "megamat pays (firm) at Pb's or Pk's point of record",
    'g': "a megamat fall of record (step 0: B, K, J) that is aa's alone",
    'h': "part G: falls on S against both halves; inside the guard; keeps the panels (firm)",
    'i': 'an APL16 read of this experiment with a realism flag',
}

PIECE2B_OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='no_term_pays_reading', point="'on T against the held-out halves ... The control mixtures on the eight "
                                          "wirings'",
         chosen=("validation2 and the APL16 somata by this experiment's half-b reading on T (the loss's terms; APL on "
                 "and off against their bars), the control mixtures by E136's score_panels on the eight wirings (no "
                 "half reading exists for them); E192's panel classes on the eight wirings beside"),
         why="the entry's words for each panel; the bars are the entry's"),
    dict(id='beyond_permuted_on_S', point="'beyond the permuted flies' (E190's, on the three-panel loss)",
         chosen="read where fitted (C's fits have no reads on T in the entry's budget); C's cell only",
         why="E190 read it on T, where its permuted fits had reads"),
    dict(id='letter_g', point="'(g) A megamat fall of record is aa's alone'",
         chosen="megamat's fits of record (step 0's B, K, J); every point's own reading beside",
         why="'of record' names megamat's fits"),
    dict(id='gate_one_a_cell', point="'two points at most' (label draws, the fitted model)",
         chosen="one point a cell, the lowest change of the three-panel loss on T against half b first",
         why="E190's step 5 chose one a cell; record and ridge of one cell are near the same gains"),
    dict(id='gate_decided_once', point="when a gate is read",
         chosen=("once its inputs are complete (every true fit ended, every falling fit's points read on T; part G's "
                 "classes read), and once only"),
         why="the order 'lowest first' needs every candidate"),
    dict(id='near_tie_scope', point="'a class whose margin is inside twice its standard error'",
         chosen=("the classes read over wirings (holds on T, megamat improves, no term pays, megamat pays, by "
                 "glomerulus, part G's falls); falls where fitted, the share kept, the share rises and beyond permuted "
                 "have no standard error and no near-tie"),
         why="E190's falls where fitted and E184's share have none"),
    dict(id='part_g_panels_wirings', point="part G's panels (48 reads)",
         chosen="the arm and its base on the three panel inputs on the eight wirings (2 x 3 x 8 = 48)",
         why="the entry's count"),
    dict(id='sets_ij', point="'validation2's sets i and j by E151's reading'",
         chosen=("E151's read_population with the set's flies and set_reference, strength error per T wiring of each "
                 "point read on T, less the family's (E171's start) on the same wiring; dropped with its reason if "
                 "E151's reader refuses a run"),
         why="the entry's fallback"),
    dict(id='fitted_model_reading', point="'its read at the fitted model'",
         chosen=("E192's form: megamat against the fitted model's own runs (A1-base) on T against half b and half a "
                 "and on the eight wirings, E139's class against A1-base, the panels against A1-base on the eight "
                 "wirings; reported, it turns no letter"),
         why="the entry's table reads the fitted model so"),
    dict(id='synapses_beside', point="'each fitted profile against APL's counted synapses' (a reading beside)",
         chosen=("not read by the score: E190's synapse_record reads E190's own lock and list; left to the write-up, "
                 "from the profile files"),
         why="no file of another experiment changes"),
)

PIECE2B_STATEMENTS: Tuple[str, ...] = (
    "The gated reads are kept in read_list_gated.csv, which a lane at a commit before piece 2b does not read; a lane "
    "takes one only under a lock that holds this amendment, and check_listed refuses a gated read its gate (gates.json) "
    "did not list with the same context, label, panel, wiring and profiles.",
    "A read at the fitted model off megamat is E192's hold_and_run_fitted_panel, gated on E192's amendment a1's three "
    "identities; on megamat E190's hold_and_run in A1, gated on E171's identity of A1.",
    "The score writes score.json (the letters, the classes, the near-ties, each fit's record, part G, the gates' "
    "inputs), score_points.csv, score_cells.csv, score_terms_T.csv, score_odor_parts.csv and score_apl16.csv (every "
    "APL16 read: E136's bands, E67's statistics and E139's calibrated APL effect; cached by tag), and logs a "
    "'Realism flag:' line for every flagged read; it simulates nothing.",
    "--part gates lists the gated reads from score.json, each gate once, and refuses past a gate's budget (120, 64, "
    "48) or the gated wave's 232.",
)


def piece2b_amendment() -> dict:
    """Amendment p2b: the gates' rules and limits, the classes' readings, the letters' rules, piece 2b's open points
    and statements (pure on the code's constants)."""
    return _js(dict(id=PIECE2B_ID, gates=dict(rules=GATE_RULES, order=list(GATE_ORDER), budgets=GATE_BUDGETS,
                                                max_points=GATE_MAX_POINTS, contexts=GATE_CONTEXT,
                                                panels={g: list(v) for g, v in GATE_PANELS.items()},
                                                wirings={g: list(v) for g, v in GATE_WIRINGS.items()},
                                                list_file=READ_LIST_GATED),
                    class_readings=CLASS_READINGS, letters=LETTER_RULES,
                    bars=dict(terms=TERM_BARS, cmix=CMIX_BAR, megamat=BAR, stages=M.STAGE_BARS, se_times=SE_TIMES),
                    shares=dict(holds=HOLDS_SHARE, rise=SHARE_RISE, megamat=MEGAMAT_SHARES, pays=PAYS_SHARE,
                                megamat_own_fall=MEGAMAT_OWN_FALL),
                    open_points=list(PIECE2B_OPEN_POINTS), statements=list(PIECE2B_STATEMENTS)))


# ---------------------------------------------------------------------------
# the score's pure functions

def per_wiring_change(point_pw: Mapping[str, Mapping[str, float]], base_pw: Mapping[str, Mapping[str, float]],
                      wirings: Sequence[str], key: str = 'loss') -> dict:
    """The per-wiring changes of `key` (point less base on the same wiring) over `wirings`, their mean and standard
    error (SD over sqrt(n)); change None while a wiring is missing on either side (pure)."""
    ws = [w for w in wirings if w in point_pw and w in base_pw and key in point_pw[w] and key in base_pw[w]]
    if len(ws) < len(wirings) or not ws:
        return dict(change=None, se=None, n=len(ws))
    d = [float(point_pw[w][key]) - float(base_pw[w][key]) for w in ws]
    m, se = Q._mean_se(d)
    return dict(change=m, se=se, n=len(d), changes=dict(zip(ws, d)))


def _se(x) -> float:
    return float(x) if x is not None and np.isfinite(float(x)) else 0.0


def fall_beyond(ch: Mapping, bar: float) -> dict:
    """'Falls' on a change (pure): its mean below -bar and below minus twice its standard error; the margin (fall less
    the bar) and whether it is a near-tie (the margin inside twice the standard error)."""
    if ch.get('change') is None:
        return dict(falls=None, margin=None, near_tie=None)
    c, se = float(ch['change']), _se(ch.get('se'))
    m = -c - float(bar)
    return dict(falls=bool(-c > bar and -c > SE_TIMES * se), margin=m, near_tie=bool(abs(m) <= SE_TIMES * se))


def worse_beyond(ch: Optional[Mapping], bar: float) -> dict:
    """'Pays' on a change (pure): its mean above the bar; the margin (change less the bar) and whether it is a near-tie."""
    if not ch or ch.get('change') is None:
        return dict(pays=None, margin=None, near_tie=None)
    c, se = float(ch['change']), _se(ch.get('se'))
    m = c - float(bar)
    return dict(pays=bool(c > bar), margin=m, near_tie=bool(abs(m) <= SE_TIMES * se))


def firm_and(items: Sequence[Tuple[Optional[bool], Optional[bool]]]) -> Tuple[Optional[bool], Optional[bool]]:
    """(value, firm value) of the conjunction of (value, near-tie) items (pure): the value None while any is None; the
    firm value True when every item is True outside a near-tie, False when one is False outside a near-tie, else
    None (a near-tie decides)."""
    vals = [v for v, _ in items]
    value = None if any(v is None for v in vals) else bool(all(vals))
    if any(v is False and not t for v, t in items):
        firm = False
    elif items and all(v is True and not t for v, t in items):
        firm = True
    else:
        firm = None
    return value, firm


def share_rises(share: Optional[float], own: Optional[float]) -> Optional[bool]:
    """'The share rises with the odors' (pure): the cell's share kept above megamat's own fit's by more than 0.25."""
    if share is None or own is None or not np.isfinite(float(share)) or not np.isfinite(float(own)):
        return None
    return bool(float(share) - float(own) > SHARE_RISE)


def megamat_pays(cell: str, change_T_b: Optional[float], se: Optional[float]) -> dict:
    """'Megamat pays for the panels' at Pb or Pk (pure): megamat's fall on T against half b under half of megamat's own
    fit's at the cell; the margin (half the own fall less the fall) and its near-tie."""
    if cell not in MEGAMAT_OWN_FALL or change_T_b is None:
        return dict(pays=None, margin=None, near_tie=None)
    half = PAYS_SHARE * MEGAMAT_OWN_FALL[cell]
    fall = -float(change_T_b)
    m = half - fall
    return dict(pays=bool(fall < half), margin=m, near_tie=bool(abs(m) <= SE_TIMES * _se(se)))


def no_term_pays(term_changes: Mapping[str, Optional[Mapping]], cmix: Optional[Mapping],
                 flags: Sequence[str]) -> dict:
    """'No term pays' (pure): validation2's six's and the APL16 somata's (on, off) changes on T against half b each no
    worse than its bar (TERM_BARS), the control mixtures' change on the eight wirings no worse than 0.027, and no
    realism flag; with each term's margin and near-tie, the value and its firm version."""
    per = {k: worse_beyond(term_changes.get(k), TERM_BARS[k]) for k in TERM_BARS}
    per['cmix'] = worse_beyond(cmix, CMIX_BAR)
    bands = not any(str(f) for f in flags if f is not None)
    items = [(None if v['pays'] is None else not v['pays'], v['near_tie']) for v in per.values()] + [(bands, False)]
    value, firm = firm_and(items)
    return dict(no_term_pays=value, no_term_pays_firm=firm, per=per, bands_kept=bands,
                pays_on=[k for k, v in per.items() if v['pays']],
                near_ties=[f'{k} worse' for k, v in per.items() if v['near_tie']])


def by_glomerulus(point_pw: Mapping[str, Mapping[str, float]], draws_pw: Sequence[Mapping[str, Mapping[str, float]]],
                  bar: float, wirings: Sequence[str] = T_WIRINGS, n_total: int = M.N_LABEL_DRAWS,
                  key: str = 'loss') -> dict:
    """'By glomerulus' (pure; E190's 'specific', E188's strength rule on the three-panel loss): per draw the per-wiring
    difference of the point's loss less the draw's on `wirings`, beaten when its mean is below -bar; specific when
    beaten by at least E188's SPECIFIC_OF of `n_total` draws (E188's `_decided`, None while the draws read cannot
    decide); the firm version counts a draw beaten only outside a near-tie and unbeaten only outside one."""
    E188 = M._e188()
    rows = []
    for dv in draws_pw:
        ch = per_wiring_change(point_pw, dv, wirings, key)
        if ch['change'] is None:
            return dict(specific=None, specific_firm=None, draws=rows, n_beaten=None)
        m, se = float(ch['change']), _se(ch['se'])
        rows.append(dict(diff=m, se=se, beaten=bool(m < -bar), near_tie=bool(abs(m + bar) <= SE_TIMES * se)))
    nb = sum(r['beaten'] for r in rows)
    spec = E188._decided(nb, len(rows), n_total, E188.SPECIFIC_OF)
    firm_beaten = sum(r['beaten'] and not r['near_tie'] for r in rows)
    maybe = sum(r['beaten'] or r['near_tie'] for r in rows)
    firm = (True if firm_beaten >= E188.SPECIFIC_OF else
            False if maybe + (n_total - len(rows)) < E188.SPECIFIC_OF else None)
    return dict(specific=spec, specific_firm=firm, draws=rows, n_beaten=int(nb))


def beyond_permuted(fall_fitted: float, perm_fitted: Optional[Sequence[float]], bar: float) -> dict:
    """'Beyond the permuted flies' where fitted (pure): the point's fall where fitted beyond every permuted fit's by more
    than the bar; 'the permuted flies fitted as far' beside (every permuted fit's fall at least the true fit's)."""
    if not perm_fitted or any(x is None for x in perm_fitted):
        return dict(beyond_permuted=None, permuted_fitted_as_far=None)
    return dict(beyond_permuted=bool(all(float(fall_fitted) > float(x) + bar for x in perm_fitted)),
                permuted_fitted_as_far=bool(all(float(x) >= float(fall_fitted) for x in perm_fitted)))


def aas_alone(change: Optional[Mapping], change_without: Optional[Mapping], bar: float = BAR) -> dict:
    """E184's 'aa's alone' on megamat's stage error (pure): its fall on T against half b beyond the bar and twice its
    standard error, and no more than the bar with aa's entries left out."""
    if not change or change.get('change') is None or not change_without or change_without.get('change') is None:
        return dict(first_clause=None, aas_alone=None)
    first = fall_beyond(change, bar)['falls']
    return dict(first_clause=first, aas_alone=bool(first and -float(change_without['change']) <= bar),
                change_without_aa=float(change_without['change']))


def fold_shares(CM, folds_: Sequence[Sequence[str]], fold_v: Mapping[int, Mapping[str, np.ndarray]],
                step1_v: Mapping[str, np.ndarray], terms: Sequence[str] = TERMS) -> List[dict]:
    """Each fold's share alone (pure on the values; a reading beside): the fold's fall on its own odors' entries over
    the accepted step-1 point's fall on them, with whether aa is in it."""
    r0 = CM.r0
    r1 = point_residuals(CM, step1_v, 'true', terms)[0]
    out = []
    for i, fo in enumerate(folds_):
        held = ~M._rows(CM, fo)
        r = point_residuals(CM, fold_v[i], 'true', terms)[0]
        l0, lf, l1 = (float(np.sqrt(np.sum(x[held] ** 2))) for x in (r0, r, r1))
        out.append(dict(fold=i, n_odors=len(fo), has_aa=WITHOUT_ODOR in set(fo), fall_fold=l0 - lf,
                        fall_step1=l0 - l1, keep_share=(l0 - lf) / (l0 - l1) if (l0 - l1) > 0 else float('nan')))
    return out


def _tri_any(vals: Sequence[Optional[bool]]) -> Optional[bool]:
    return True if any(v is True for v in vals) else (None if not vals or any(v is None for v in vals) else False)


def outcome_letters(identity_failed: bool, cells: Mapping[str, Mapping], points: Sequence[Mapping],
                    step0_falls: Optional[Mapping] = None, part_g: Optional[Mapping] = None,
                    flags: Sequence[str] = ()) -> dict:
    """The outcome (pure on the score's rows): the first of (z), (a), (b), (c), (d) that is true once every letter before
    it is false (None, with the letter that waits, otherwise), and (e) to (i) beside (LETTER_RULES). `cells` the true
    fits' records by cell (status, falls_where_fitted, holds, share_rises), `points` their points (falls_where_fitted,
    holds_on_T, holds_on_T_firm, t_read, megamat_pays_firm), `step0_falls` step 0's falls of record by point, `part_g`
    part G's classes, `flags` every APL16 read's realism flag. A class a near-tie decides turns no letter."""
    true = [cells.get(c) for c in CELLS]
    ended = all(c is not None and c.get('status') == 'ended' for c in true)
    falling = [c for c in true if c and c.get('falls_where_fitted') is True]
    fall_cells = {c['cell'] for c in falling}
    pts = [p for p in points if p.get('cell') in fall_cells]
    holds_odors = {c['cell']: c.get('holds') for c in true if c}
    hT = [p.get('holds_on_T_firm') if p.get('t_read') else None for p in pts]
    hO = [holds_odors.get(p['cell']) for p in pts]
    letters: Dict[str, Optional[bool]] = {'z': bool(identity_failed)}
    a_vals = [True if t is True and o is True else False if t is False or o is False else None
              for t, o in zip(hT, hO)]
    letters['a'] = True if any(v is True for v in a_vals) else (
        None if not ended or any(v is None for v in a_vals) else False)
    # (b) and (c) in three-valued logic, as their rules read: a point whose holding on T is a near-tie leaves a letter
    # waiting only where its value would change that letter.
    if not ended:
        letters['b'] = None
    else:
        exists = True if any(t is True for t in hT) else None if any(t is None for t in hT) else False
        every = [True if t is False or o is False else False if t is True and o is True else None
                 for t, o in zip(hT, hO)]
        every_v = False if any(v is False for v in every) else None if any(v is None for v in every) else True
        letters['b'] = (False if exists is False or every_v is False else True if exists and every_v else None)
    if not ended:
        letters['c'] = None
    elif not falling:
        letters['c'] = False
    else:
        letters['c'] = (None if not pts else False if any(t is True for t in hT)
                        else None if any(t is None for t in hT) else True)
    letters['d'] = None if not ended else bool(not falling)
    first, waits = None, None
    for k in ('z', 'a', 'b', 'c', 'd'):
        if letters[k] is True:
            first = k
            break
        if letters[k] is None:
            waits = k
            break
    beside = []
    e = _tri_any([c.get('share_rises') for c in true if c])
    if e:
        beside.append('e')
    f = _tri_any([p.get('megamat_pays_firm') for p in points if p.get('cell') in MEGAMAT_OWN_FALL
                  and p.get('role') == 'record'])
    if f:
        beside.append('f')
    g = _tri_any([(v or {}).get('aas_alone') for v in (step0_falls or {}).values()])
    if g:
        beside.append('g')
    pg = part_g or {}
    h = dict(falls_S=pg.get('falls_S_firm'), inside_guard=pg.get('passes_guard'), keeps_panels=pg.get('keeps_firm'))
    if h['falls_S']:
        beside.append('h')
    fl = [str(x) for x in flags if x is not None and str(x)]
    if fl:
        beside.append('i')
    near = sorted({f"{p['label']}: {n}" for p in points for n in p.get('near_ties') or []}
                  | {f'part G: {n}' for n in pg.get('near_ties') or []})
    return dict(first=first, waits_on=waits if first is None else None, letters=letters, beside=beside,
                e=e, f=f, g=g, h=h, i=len(fl), near_ties=near,
                e_cells=[c['cell'] for c in true if c and c.get('share_rises')],
                f_cells=[p['cell'] for p in points if p.get('megamat_pays_firm') and p.get('role') == 'record'],
                g_points=[k for k, v in (step0_falls or {}).items() if (v or {}).get('aas_alone')])


def gate_choice(gate: str, inputs: Mapping) -> Optional[dict]:
    """A gate's choice from the score's gate inputs (pure; GATE_RULES): None while its inputs are not complete; the
    label draws' and the fitted model's chosen points (one a cell, at most GATE_MAX_POINTS, the lowest change on T
    against half b first), part G's panels open or not."""
    x = inputs.get(gate) or {}
    if not x.get('ready'):
        return None
    if gate == 'part_g_panels':
        cls = x.get('e139_class')
        ok = bool(x.get('falls_S') is True and cls is not None and cls != STRENGTH_COST)
        return dict(open=ok, falls_S=x.get('falls_S'), e139_class=cls)
    key = 'holds_on_odors' if gate == 'label_draws' else 'holds_on_T'
    cand = [p for p in x.get('points') or [] if p.get(key) is True and p.get('t_read')]
    cand.sort(key=lambda p: (float(p['change_T_b']) if p.get('change_T_b') is not None else float('inf'),
                             str(p['label'])))
    chosen, cells = [], set()
    for p in cand:
        if p['cell'] in cells:
            continue
        chosen.append(dict(p))
        cells.add(p['cell'])
        if len(chosen) >= GATE_MAX_POINTS:
            break
    return dict(chosen=chosen, n_candidates=len(cand))


# ---------------------------------------------------------------------------
# the score's readings

def label_gains(label: str, context: str = FAMILY) -> np.ndarray:
    """A listed point's 180 gains (E190's gain_index) from the profile files of its first listed read with profiles."""
    rl = read_list()
    hit = rl[(rl['label'] == label) & (rl['context'] == context) & (rl['profiles'] != '')]
    if not len(hit):
        raise RuntimeError(f'{label} is not listed with profiles')
    profs = row_profiles(hit.iloc[0].to_dict())
    idx = M.gain_index(M.free_glomeruli())
    g = np.zeros(len(idx))
    for i, (s, gl) in enumerate(idx):
        if s in profs and gl in profs[s].index:
            g[i] = float(profs[s][gl])
    return g


def label_profiles(label: str, context: str = FAMILY) -> str:
    """A listed point's profiles (its first listed read's JSON)."""
    rl = read_list()
    hit = rl[(rl['label'] == label) & (rl['context'] == context) & (rl['profiles'] != '')]
    if not len(hit):
        raise RuntimeError(f'{label} is not listed with profiles')
    return str(hit.iloc[0]['profiles'])


def t_values(label: str, terms: Sequence[str] = TERMS, halves: Sequence[str] = HALVES,
             context: str = FAMILY) -> Optional[dict]:
    """A point's per-wiring entries on T by half ({half: {term: {wiring: values}}}) and whether every hold met its
    rates; None while a read is not done."""
    vals, held = {}, True
    for h in halves:
        pv = point_values(label, T_WIRINGS, h, terms, context)
        if pv is None:
            return None
        vals[h] = pv['per_wiring']
        held &= bool(pv['held'])
    return dict(vals=vals, held=held)


def _term_col(k: str) -> str:
    return k.replace('/', '_')


def t_record(label: str, fam: Mapping, fam_wo: Mapping, bar: float) -> Optional[dict]:
    """A point's readings on T against both halves (`readings_of`), its changes from the family per wiring (the loss,
    every term; the APL16 somata with APL on and off and validation2's six against half b, TERM_KEYS; megamat's with
    aa's entries left out), and 'holds on T' (`fall_beyond` of the loss on both halves, beyond `bar`) with its firm
    version; None while a read on T is not done. A hold at a bound gives no class."""
    tv = t_values(label)
    if tv is None:
        return None
    rd = readings_of(tv['vals'], fam['frames'])
    rd_wo = readings_of(tv['vals'], fam['frames'], (WITHOUT_ODOR,))
    out = dict(held=tv['held'], readings=rd, vals=tv['vals'])
    for h in HALVES:
        pw, fw = rd[f'per_wiring_{h}'], fam[f'per_wiring_{h}']
        out[f'loss_{h}'] = per_wiring_change(pw, fw, T_WIRINGS, 'loss')
        for t in TERMS:
            out[f'{t}_{h}'] = per_wiring_change(pw, fw, T_WIRINGS, t)
    out['terms_b'] = {k: per_wiring_change(rd['per_wiring_b'], fam['per_wiring_b'], T_WIRINGS, key)
                      for k, key in TERM_KEYS.items()}
    out['megamat_b_without_aa'] = per_wiring_change(rd_wo['per_wiring_b'], fam_wo['per_wiring_b'], T_WIRINGS,
                                                    'megamat')
    fb, fa = fall_beyond(out['loss_b'], bar), fall_beyond(out['loss_a'], bar)
    v, firm = firm_and([(fb['falls'], fb['near_tie']), (fa['falls'], fa['near_tie'])])
    out.update(fall_b=fb, fall_a=fa, holds_on_T=v if tv['held'] else None, holds_on_T_firm=firm if tv['held'] else None)
    return out


def draw_losses(label: str, frames_b: Mapping[str, object]) -> Optional[Dict[str, dict]]:
    """A label draw's per-wiring three-panel loss on T against half b (`term_errors` of each wiring's own views), None
    while not read."""
    pv = point_values(label, T_WIRINGS, 'b', TERMS)
    if pv is None:
        return None
    return {w: term_errors(frames_b, {t: pv['per_wiring'][t][w] for t in TERMS}) for w in T_WIRINGS}


def fold_record(fit: Mapping, CM, folds_: Sequence[Sequence[str]]) -> Optional[dict]:
    """'Holds on odors left out' of a fit whose folds are read (E190's `fold_record` with this experiment's
    `fold_keep` on the fit's terms) and each fold's share alone; None while a fold read is missing or step 1 accepted
    no point."""
    terms = tuple(fit.get('terms') or TERMS)
    rl = read_list()
    rl = rl[(rl['kind'] == 'fold') & (rl['fit'] == fit['fit'])]
    labs = {int(str(r.fold)): str(r.label) for r in rl.itertuples()}
    if len(labs) < len(folds_):
        return None
    fv = {}
    for i, lab in labs.items():
        v = point_values(lab, S_WIRINGS, 'a', terms)
        if v is None:
            return None
        fv[i] = v['v']
    acc = fit['steps'][0].get('accepted')
    if not acc:
        return dict(holds=None, keep_share=None, why='step 1 accepted no point')
    s1 = point_values(acc, S_WIRINGS, 'a', terms)
    if s1 is None:
        return None
    k = fold_keep(CM, folds_, fv, s1['v'], terms)
    return dict(k, step1_point=acc, fold_labels=labs, fold_shares=fold_shares(CM, folds_, fv, s1['v'], terms))


def name_loader(context: str, label: str):
    """E136's loader of a name's runs: this experiment's read; for part G's arms E192's where this experiment has none
    (its D1 reads on T)."""
    def load(pt, claw_after: bool = False):
        try:
            r = load_run(read_tag(context, label, pt.panel, pt.wiring))
        except ValueError:
            r = None
        if r is None and context == G_CONTEXT:
            try:
                r = Q.load_run(Q.read_tag(G_CONTEXT, label, pt.panel, pt.wiring))
            except ValueError:
                r = None
        return r
    return load


@contextlib.contextmanager
def registered(loaders: Mapping[str, object]):
    """E136's module (E139's measure) with `loaders` registered as its variants and its outputs in this experiment's
    folder, for the block (E192's `registered` with this experiment's folder)."""
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            yield F
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)


def reading_on(F, names: Sequence[str], wirings: Sequence[str], half: Optional[str]) -> Dict[str, dict]:
    """E189's `reading_scores`' values on any wirings and half (S against half b is not one of E189's readings)."""
    F0 = M._e136()
    out = {}
    for n in names:
        sc = F.score_megamat(n, F0.LOSS_STAGES, half, list(wirings))
        if sc is not None:
            out[n] = F.megamat_values(sc, F0.LOSS_STAGES, list(wirings))
    return out


APL16_ROWS = 'score_apl16.csv'


def apl16_rows(F, tags: Sequence[str], times: Mapping[str, str], log=print) -> pd.DataFrame:
    """Every APL16 read's bands and APL effect (E136's `apl16_rows` of one run: E67's full_row, `apl16_realism`, the
    largest counts; E139's calibrated `apl_effect_parts`, prefixed cal_), cached in score_apl16.csv by tag and its read's
    time; a 'Realism flag:' line for every flagged read."""
    from experiments import E139_normalization_ladder as E139
    from experiments.E67_apl_effect_fits import full_row
    from kcq import stage_readings as R
    p = out_dir() / APL16_ROWS
    old = pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag', 'read_time'])
    cache = {str(r['tag']): r for r in old.to_dict('records')
             if str(r.get('read_time')) == str(times.get(str(r['tag'])))}
    rows, n_new = [], 0
    for tag in tags:
        if tag in cache:
            rows.append(cache[tag])
            continue
        run = load_run(tag)
        if run is None:
            continue
        ctx, lab, _, w = parse_tag(tag)
        o = {c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in R.CONDITIONS}
        row = dict(tag=tag, context=ctx, label=lab, wiring=w, read_time=times.get(tag), **full_row(o))
        row.update(F.apl16_realism(o['on'][0], o['off'][0]))
        for c in R.CONDITIONS:
            row[f'max_count_{c}'] = float(o[c][1].to_numpy(dtype=float).max())
        try:
            row.update({f'cal_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(run)).items()})
        except Exception as e:      # a reading beside; the row says what it could not read
            row['cal_failed'] = f'{type(e).__name__}: {e}'[:300]
        rows.append(row)
        n_new += 1
    df = pd.DataFrame(rows)
    if n_new:
        _write_csv(df, APL16_ROWS)
    for r in rows:
        fl = r.get('realism_flag')
        if isinstance(fl, str) and fl and fl not in ('nan', 'None', 'False'):
            log(f"Realism flag: E193 {r['tag']} on the APL16 input, {r['wiring']}: {fl}")
    log(f'E193 score: {len(rows)} APL16 reads ({n_new} new)')
    return df


def _flags(df: pd.DataFrame, tags: Sequence[str]) -> List[str]:
    if not len(df):
        return []
    x = df[df['tag'].astype(str).isin(set(tags))]
    return [str(f) for f in x.get('realism_flag', pd.Series(dtype=object))
            if isinstance(f, str) and f and f not in ('nan', 'None', 'False')]


def sets_ij(label: str, context: str = FAMILY) -> dict:
    """Validation2's sets i and j by E151's reading (a reading beside): each set's strength error per T wiring of the
    point's validation2 read less the family's (E171's start) on the same wiring, its mean and standard error; a set
    E151's reader refuses is dropped with its reason (the entry's fallback)."""
    from experiments import E151_validation2_other_flies as E151
    out = {}
    for s in SETS_IJ:
        try:
            cache, ref = E151._fly_cache(E151.set_flies(s)), E151.set_reference(s)
            d = {}
            for w in T_WIRINGS:
                run = load_run(read_tag(context, label, V2, w))
                if run is None:
                    raise FileNotFoundError(f'{label} on validation2, {w}: not read')
                key = ('sets_ij_family', s, w)
                if key not in _C:
                    base = M._e171().start_of(FAMILY, w, V2)[1]
                    _C[key] = float(E151.score_population(E151.read_population(base, w, cache), ref)[1].views['strength'])
                a = float(E151.score_population(E151.read_population(run, w, cache), ref)[1].views['strength'])
                d[w] = a - _C[key]
            m, se = Q._mean_se(list(d.values()))
            out[s] = dict(change=m, se=se, changes=d)
        except Exception as e:      # the entry's fallback: the set is dropped and the score says why
            out[s] = dict(dropped=f'{type(e).__name__}: {e}'[:300])
    return out


def point_odor_parts(tvals_b: Mapping[str, Mapping[str, np.ndarray]], fam: Mapping) -> pd.DataFrame:
    """Each (term, stage, odor)'s part of a point's fall on T against half b (`odor_parts` per wiring, the mean over T's
    wirings; a lead)."""
    E184 = M._e184()
    rows = []
    for t in TERMS:
        E = fam['frames']['b'][t]
        per = []
        for w in T_WIRINGS:
            rb = E184.residuals(E, tvals_b[t][w])
            r0 = E184.residuals(E, fam['vals']['b'][t][w])
            per.append(odor_parts(E, rb, r0).set_index(['stage', 'odor'])['fall_sq'])
        pt = pd.concat(per, axis=1).mean(axis=1).rename('fall_sq').reset_index()
        rows.append(pt.assign(term=t))
    out = pd.concat(rows, ignore_index=True)
    tot = float(out['fall_sq'].sum())
    out['share'] = out['fall_sq'] / tot if tot != 0 else np.nan
    return out


def load_gates() -> dict:
    """gates.json's gates ({gate: record}), empty before the first --part gates."""
    fresh(out_dir())
    return (_read_json(out_dir() / GATES_FILE) or {}).get('gates') or {}


# ---------------------------------------------------------------------------
# the score

def part_score(log=print) -> dict:
    """The score (no simulation; under the committed lock with piece 2's amendment): each true fit's record ('falls
    where fitted', the share kept on odors left out and each fold's alone, 'the share rises'), W's share, the permuted
    fits' falls; each point of record and the ridge's: 'holds on T' (the three-panel loss against both halves), 'no
    term pays', 'megamat improves', 'megamat pays', 'by glomerulus' against its label draws, 'beyond the permuted
    flies', E184's 'aa's alone' on its megamat term, with the readings beside (every term on T, the odors' parts of the
    fall, validation2's sets i and j, megamat's co-response and the boutons' share of APL's inhibition, the factor on
    APL, the gains at their bound); each point at the fitted model against the fitted model's own runs; part G (E191's
    'falls' on S against both halves, E139's class, E192's 'keeps the panels'); the bands and the APL effect of every
    APL16 read (`apl16_rows`, 'Realism flag:' lines); the letters (`outcome_letters`) with the near-ties; the gates'
    inputs. Writes score.json, score_points.csv, score_cells.csv, score_terms_T.csv, score_odor_parts.csv and
    score_apl16.csv."""
    lock = require_lock(check_git=False)
    if PIECE2_KEY not in lock:
        raise RuntimeError("piece 2's amendment is not in the lock")
    return _score(lock, log)


def _score(lock: Mapping, log=print) -> dict:
    t0 = time.time()
    F0, E189 = M._e136(), M._e189()
    bar = three_panel_bar(lock)
    fits = load_fits()
    gates = load_gates()
    fl = [list(f) for f in lock['folds']['folds']]
    mega_odors = set(M._megamat_odors())
    mega_fl = [[o for o in f if o in mega_odors] for f in fl]
    rt = reads_table()
    done = set(rt['tag'].astype(str))
    rti = rt.set_index('tag') if len(rt) else pd.DataFrame()
    times = {str(r['tag']): str(r.get('time')) for r in rt.to_dict('records')}
    fam = family_readings(log)
    fam_wo = readings_of(fam['vals'], fam['frames'], (WITHOUT_ODOR,))
    s0 = _read_json(out_dir() / 'step0.json')
    order = list(fits.get('order') or [])

    # the fits: falls where fitted, the folds, W's share, the permuted fits
    cells: Dict[str, dict] = {}
    for fid in order:
        f = fits['fits'][fid]
        terms = tuple(f.get('terms') or TERMS)
        pts = M.fit_points(f)
        c = dict(fit=fid, cell=f['cell'], kind=f['kind'], target=f['target'], status=f['status'], k=f['k'],
                 loss0=f['loss0'], loss=f['loss'], ended=f.get('ended'), terms=list(terms),
                 record=(pts.get('record') or {}).get('label'), ridge=(pts.get('ridge') or {}).get('label'),
                 fall_fitted=(f['loss0'] - pts['record']['loss']) if 'record' in pts else 0.0)
        if f['kind'] == 'true':
            c['falls_where_fitted'] = falls_where_fitted(f, bar)
        if f['kind'] in ('true', 'mega') and f.get('folds_listed'):
            try:
                CM = cell_map(f['cell'], terms, lock, perms=False)
                fr = fold_record(f, CM, fl if f['kind'] == 'true' else mega_fl)
            except RuntimeError as e:      # a done read that does not load yet (NFS): the share waits
                log(f'E193 score: {fid} folds not read ({e})')
                fr = None
            c.update(fr or dict(holds=None, keep_share=None))
        cells[fid] = c
    w_share = (cells.get(W_FIT) or {}).get('keep_share')
    for cell in CELLS:
        if cell in cells:
            own = w_share if cell == MEGAMAT_ONLY_CELL else MEGAMAT_SHARES[cell]
            cells[cell].update(megamat_share=own, share_rises=share_rises(cells[cell].get('keep_share'), own))
    perm = [cells[fid] for fid in order if cells[fid]['kind'] == 'perm']
    perm_cell = perm[0]['cell'] if perm else None
    perm_fitted = ([p['loss0'] - p['loss'] for p in perm] if len(perm) == len(PERM_TARGETS)
                   and all(p['status'] == 'ended' for p in perm) else None)

    # the points of the true fits, on T
    points: List[dict] = []
    term_rows: List[dict] = []
    odor_rows: List[pd.DataFrame] = []
    for cell in CELLS:
        f = fits['fits'].get(cell)
        if not f or f.get('status') != 'ended':
            continue
        pts = M.fit_points(f)
        t_labels = set((f.get('t_listed') or {}).get('labels') or [])
        seen = set()
        for role in ('record', 'ridge'):
            if role not in pts or pts[role]['label'] in seen:
                continue
            lab = pts[role]['label']
            seen.add(lab)
            p = dict(fit=cell, cell=cell, role=role, label=lab, name=f'{FAMILY}-{lab}', loss=pts[role]['loss'],
                     fall_fitted=float(f['loss0']) - float(pts[role]['loss']))
            p['falls_where_fitted'] = bool(p['fall_fitted'] > bar)
            p.update(holds_on_odors=cells[cell].get('holds'), keep_share=cells[cell].get('keep_share'),
                     share_rises=cells[cell].get('share_rises'))
            p.update(beyond_permuted(p['fall_fitted'], perm_fitted if cell == perm_cell else None, bar))
            tr = None
            if lab in t_labels:
                try:
                    tr = t_record(lab, fam, fam_wo, bar)
                except RuntimeError as e:
                    log(f'E193 score: {lab} on T not read ({e})')
            p['t_read'] = tr is not None
            near: List[str] = []
            if tr is not None:
                p.update(held_T=tr['held'], holds_on_T=tr['holds_on_T'], holds_on_T_firm=tr['holds_on_T_firm'],
                         change_T_b=tr['loss_b']['change'], se_T_b=tr['loss_b']['se'],
                         change_T_a=tr['loss_a']['change'], se_T_a=tr['loss_a']['se'],
                         **{f'{x}_{t}_T_{h}': tr[f'{t}_{h}'][x] for t in TERMS for h in HALVES
                            for x in ('change', 'se')},
                         **{f'{x}_term_{_term_col(k)}_T_b': v[x] for k, v in tr['terms_b'].items()
                            for x in ('change', 'se')})
                near += [f'holds on T, half {h}' for h in HALVES if tr[f'fall_{h}']['near_tie']]
                p.update(aas_alone(tr['megamat_b'], tr['megamat_b_without_aa']))
                for h in HALVES:
                    for w, d in tr['readings'][f'per_wiring_{h}'].items():
                        term_rows.append(dict(label=lab, cell=cell, role=role, half=h, wiring=w, **{
                            k: v for k, v in d.items() if isinstance(v, float)},
                            **{f'family_{k}': v for k, v in fam[f'per_wiring_{h}'][w].items() if isinstance(v, float)}))
                try:
                    odor_rows.append(point_odor_parts(tr['vals']['b'], fam).assign(label=lab, cell=cell, role=role))
                except Exception as e:      # a reading beside
                    log(f'E193 score: {lab} odor parts not read ({type(e).__name__}: {e})')
                p['sets_ij'] = sets_ij(lab)
                got = [rti.loc[t] for t in (read_tag(FAMILY, lab, pn, w) for pn in T_PANELS for w in T_WIRINGS)
                       if len(rti) and t in rti.index]
                p['apl_factor_T'] = float(np.mean([float(g['apl_factor']) for g in got])) if got else None
                co = [rti.loc[t] for t in (read_tag(FAMILY, lab, PANEL, w) for w in T_WIRINGS)
                      if len(rti) and t in rti.index]
                p['co_error_T'] = (float(np.mean([float(g['co_error']) for g in co])) if co and
                                   all(pd.notna(g.get('co_error')) for g in co) else None)
                sh = []
                for w in T_WIRINGS:
                    tg = read_tag(FAMILY, lab, PANEL, w)
                    if tg in done:
                        sh.append(N.bouton_share(load_run(tg), w))
                ok = [x for x in sh if x is not None]
                p['bouton_share_T'] = float(np.mean(ok)) if ok else None
            try:
                g = label_gains(lab)
                p['n_at_bound'] = int((np.abs(g) >= M.S_MAX - 1e-9).sum())
                p['n_gains'] = int((g != 0).sum())
            except RuntimeError:
                pass
            p['near_ties'] = near
            points.append(p)

    # the label draws (gated) on T against half b
    for gp in ((gates.get('label_draws') or {}).get('chosen') or []):
        p = next((x for x in points if x['label'] == gp['label']), None)
        if p is None or not p.get('t_read'):
            continue
        tv = t_values(p['label'], halves=('b',))
        if tv is None:
            continue
        ppw = {w: term_errors(fam['frames']['b'], {t: tv['vals']['b'][t][w] for t in TERMS}) for w in T_WIRINGS}
        dl = [draw_losses(d['label'], fam['frames']['b']) for d in gp.get('draws') or []]
        if len(dl) == M.N_LABEL_DRAWS and all(x is not None for x in dl):
            bg = by_glomerulus(ppw, dl, bar)
            p.update(by_glomerulus=bg['specific'], by_glomerulus_firm=bg['specific_firm'],
                     by_glomerulus_draws=bg['draws'], n_draws_beaten=bg['n_beaten'])
            p['near_ties'] += [f'by glomerulus, draw {i + 1}' for i, r in enumerate(bg['draws']) if r['near_tie']]

    # the readings on E136's measure: megamat on T and the eight wirings, the panels, part G, the fitted model
    pnames = {p['name']: (FAMILY, p['label']) for p in points if p.get('t_read')}
    fitted_pts = [dict(x) for x in (gates.get('fitted_model') or {}).get('chosen') or []]
    anames = {f'{FITTED}-{x["label"]}': (FITTED, x['label']) for x in fitted_pts}
    gn, gb = f'{G_CONTEXT}-{Q.GAIN_ARM}', f'{G_CONTEXT}-{Q.LINEAR}'
    loaders = {n: name_loader(c, lab) for n, (c, lab) in {**pnames, **anames}.items()}
    loaders.update({gn: name_loader(G_CONTEXT, Q.GAIN_ARM), gb: name_loader(G_CONTEXT, Q.LINEAR)})
    if anames:
        loaders[FITTED_NAME] = Q.fitted_loader()
    apl_tags = sorted(t for t in done if _panel_of(t) == APL16)
    part_g: dict = dict(arm=gn, base=gb)
    fitted_rows: List[dict] = []
    with registered(loaders) as F:
        apl = apl16_rows(F, apl_tags, times, log)
        names = list(pnames) + list(anames) + ([FITTED_NAME] if anames else [])
        vals = {}
        for rd in ('T_b', 'T_a', 'all8'):
            vals[rd], _, _ = E189.reading_scores(F, [F0.FAMILY, *names], rd)
        eight = [n for n in pnames if n in vals['all8']]
        e8 = E189.eight_classes(F, eight) if eight else {}
        pv_fam = F.panel_values(F.score_panels(F0.FAMILY, wirings=list(ALL_WIRINGS)), F0.FAMILY) if pnames else {}
        for p in points:
            n = p['name']
            if n not in pnames:
                continue
            fb = E189.fall_class(vals['T_b'].get(n) or {}, vals['T_b'].get(F0.FAMILY) or {}) \
                if n in vals['T_b'] else dict(change=None, se=None, confirmed=None)
            fa = E189.fall_class(vals['T_a'].get(n) or {}, vals['T_a'].get(F0.FAMILY) or {}) \
                if n in vals['T_a'] else dict(change=None, se=None, confirmed=None)
            p.update(megamat_change_T_b=fb.get('change'), megamat_se_T_b=fb.get('se'),
                     megamat_change_T_a=fa.get('change'), megamat_se_T_a=fa.get('se'))
            sc_all8 = N.stage_changes(vals, n, F0.FAMILY, 'all8')
            p.update({f'stage_change_all8_{k}': v for k, v in (sc_all8 or {}).items()})
            stage_ok = None if sc_all8 is None else bool(not any(v > M.STAGE_BARS[k] for k, v in sc_all8.items()))
            ec = e8.get(n) or {}
            p.update(e139_class=ec.get('cls'), e139_improves=ec.get('improves'),
                     e139_stage_worse=(ec.get('all_eight') or {}).get('stage_worse'))
            items = []
            for h, x in (('b', fb), ('a', fa)):
                fx = fall_beyond(x, BAR)
                items.append((fx['falls'], fx['near_tie']))
                if fx['near_tie']:
                    p['near_ties'].append(f'megamat improves, half {h}')
            items += [(ec.get('improves') if ec.get('cls') is not None else None, False), (stage_ok, False)]
            p['megamat_improves'], p['megamat_improves_firm'] = firm_and(items)
            mp = megamat_pays(p['cell'], fb.get('change'), fb.get('se'))
            p.update(megamat_pays=mp['pays'], megamat_pays_firm=None if mp['near_tie'] else mp['pays'])
            if mp['near_tie']:
                p['near_ties'].append('megamat pays')
            try:
                pv = F.panel_values(F.score_panels(n, wirings=list(ALL_WIRINGS)), n)
                ch = Q.panel_changes(pv, pv_fam, list(ALL_WIRINGS))
            except Exception as e:      # a panel read that does not load: the class waits
                log(f'E193 score: {n} panels not read ({type(e).__name__}: {e})')
                ch = {}
            flags = _flags(apl, [read_tag(FAMILY, p['label'], APL16, w) for w in ALL_WIRINGS])
            nt = no_term_pays(_terms_b_of(p), ch.get(CMIX_KEY), flags)
            p.update(no_term_pays=nt['no_term_pays'], no_term_pays_firm=nt['no_term_pays_firm'],
                     pays_on=nt['pays_on'], bands_kept=nt['bands_kept'],
                     cmix_change_all8=(ch.get(CMIX_KEY) or {}).get('change'), panel_changes_all8=ch,
                     panel_classes_all8={k: v for k, v in Q.panel_classes(ch, flags).items()} if ch else None)
            p['near_ties'] += [f'no term pays: {x}' for x in nt['near_ties']]
        # part G: E191's 'falls' on S against both halves, E139's class on the eight wirings, the panels
        sv = {h: reading_on(F, [gn, gb], S_WIRINGS, h) for h in ('fit', 'held')}
        fcs = {h: M._a2().change_class({'S': sv[h]}, gn, gb, 'S') for h in ('fit', 'held')}
        part_g.update({f'change_S_{h}': fcs[h].get('change') for h in ('fit', 'held')},
                      **{f'se_S_{h}': fcs[h].get('se') for h in ('fit', 'held')})
        if all(fcs[h].get('beyond') is not None for h in fcs):
            fb_ = [fall_beyond(fcs[h], BAR) for h in ('fit', 'held')]
            part_g['falls_S'], part_g['falls_S_firm'] = firm_and([(x['falls'], x['near_tie']) for x in fb_])
            part_g['near_ties'] = [f'falls on S, half {"a" if h == "fit" else "b"}'
                                   for h, x in zip(('fit', 'held'), fb_) if x['near_tie']]
        else:
            part_g.update(falls_S=None, falls_S_firm=None, near_ties=[])
        g8 = N.guard_record(F, gn, ALL_WIRINGS)
        part_g.update(e139_class=g8.get('cls'), passes_guard=g8.get('improves') if g8.get('cls') else None,
                      guard=g8, guard_vs_base=N.guard_record(F, gn, ALL_WIRINGS, gb))
        gtags = [read_tag(G_CONTEXT, a, pn, w) for a in G_ARMS for pn in G_PANELS for w in ALL_WIRINGS]
        if all(t in done for t in gtags):
            chp = Q.panel_changes(F.panel_values(F.score_panels(gn, wirings=list(ALL_WIRINGS)), gn),
                                  F.panel_values(F.score_panels(gb, wirings=list(ALL_WIRINGS)), gb), list(ALL_WIRINGS))
            pc = Q.panel_classes(chp, _flags(apl, [read_tag(G_CONTEXT, Q.GAIN_ARM, APL16, w) for w in ALL_WIRINGS]))
            part_g.update(panel_changes=chp, keeps=pc['keeps'], keeps_firm=pc['keeps_firm'],
                          panel_near_ties=pc['near_ties'])
        else:
            part_g.update(keeps=None, keeps_firm=None)
        # the fitted model: each gated point against the fitted model's own runs (E192's form; reported)
        if anames:
            pv_a1 = F.panel_values(F.score_panels(FITTED_NAME, wirings=list(ALL_WIRINGS)), FITTED_NAME)
            for n, (_, lab) in anames.items():
                r = dict(name=n, label=lab)
                for rd in ('T_b', 'T_a', 'all8'):
                    a, b = (vals.get(rd) or {}).get(n), (vals.get(rd) or {}).get(FITTED_NAME)
                    fc = E189.fall_class(a, b) if a and b else {}
                    r.update({f'change_{rd}': fc.get('change'), f'se_{rd}': fc.get('se')})
                if n in (vals.get('all8') or {}):
                    gf = N.guard_record(F, n, ALL_WIRINGS, FITTED_NAME)
                    r.update(e139_class_vs_fitted=gf.get('cls'), passes_guard_vs_fitted=gf.get('improves'))
                try:
                    chf = Q.panel_changes(F.panel_values(F.score_panels(n, wirings=list(ALL_WIRINGS)), n), pv_a1,
                                          list(ALL_WIRINGS))
                    r.update(panel_changes=chf, **{k: v for k, v in Q.panel_classes(
                        chf, _flags(apl, [read_tag(FITTED, lab, APL16, w) for w in ALL_WIRINGS])).items()})
                except Exception as e:      # the fitted model's panels wait
                    r['panels_why'] = f'{type(e).__name__}: {e}'[:300]
                fitted_rows.append(r)

    # the letters and the gates' inputs
    flags_all = _flags(apl, list(apl['tag'])) if len(apl) else []
    id_failed = identity_state(lock) == 'failed'
    true_cells = {c: cells[c] for c in CELLS if c in cells}
    letters = outcome_letters(id_failed, true_cells, points, s0.get('falls'), part_g, flags_all)
    ended = all(c in cells and cells[c]['status'] == 'ended' for c in CELLS)
    fall_pts = [p for p in points if (cells.get(p['cell']) or {}).get('falls_where_fitted')]
    t_complete = ended and all(p.get('t_read') for p in fall_pts)
    gate_pts = [dict(label=p['label'], cell=p['cell'], fit=p['fit'], role=p['role'], change_T_b=p.get('change_T_b'),
                     holds_on_odors=p.get('holds_on_odors'), holds_on_T=p.get('holds_on_T'), t_read=p.get('t_read'))
                for p in fall_pts]
    gate_inputs = dict(
        label_draws=dict(ready=bool(t_complete and all(cells[p['cell']].get('holds') is not None
                                                        or cells[p['cell']].get('why') for p in fall_pts)),
                         points=gate_pts),
        fitted_model=dict(ready=bool(t_complete), points=gate_pts),
        part_g_panels=dict(ready=bool(part_g.get('falls_S') is not None and part_g.get('e139_class') is not None),
                           falls_S=part_g.get('falls_S'), e139_class=part_g.get('e139_class')))
    rec = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], bar=bar, identity=identity_state(lock),
               letters=letters, letter_rules=LETTER_RULES, class_readings=CLASS_READINGS, outcomes=OUTCOMES,
               cells=cells, points=points, perm=dict(cell=perm_cell, fitted=perm_fitted), part_g=part_g,
               fitted_model=fitted_rows, gate_inputs=gate_inputs, gates=gates,
               step0_falls=s0.get('falls'), n_apl16_reads=int(len(apl)), n_flagged=len(flags_all),
               seconds=round(time.time() - t0, 1), **_commits())
    _write_csv(pd.DataFrame(points), 'score_points.csv')
    _write_csv(pd.DataFrame(list(cells.values())), 'score_cells.csv')
    if term_rows:
        _write_csv(pd.DataFrame(term_rows), 'score_terms_T.csv')
    if odor_rows:
        _write_csv(pd.concat(odor_rows, ignore_index=True), 'score_odor_parts.csv')
    _write_json(out_dir() / SCORE_FILE, rec)
    log(f"E193 score: outcome {letters['first']}"
        + (f" (waits on ({letters['waits_on']}))" if letters.get('waits_on') else '')
        + f"; beside {letters['beside']}; near-ties {letters['near_ties']}; {len(points)} points, "
          f"{len(apl)} APL16 reads, {len(flags_all)} flagged; {rec['seconds']:.0f} s")
    return rec


def _panel_of(tag: str) -> Optional[str]:
    try:
        return parse_tag(tag)[2]
    except ValueError:
        return None


def _terms_b_of(p: Mapping) -> Dict[str, dict]:
    """A point's term changes on T against half b with their standard errors (TERM_KEYS), as `no_term_pays` reads
    them."""
    return {k: dict(change=p.get(f'change_term_{_term_col(k)}_T_b'), se=p.get(f'se_term_{_term_col(k)}_T_b'))
            for k in TERM_KEYS}


# ---------------------------------------------------------------------------
# the gated reads

def gates_path() -> Path:
    return out_dir() / GATES_FILE


def draw_label(label: str, j: int) -> str:
    """A label draw's label: 'E193l-<the point's label without E193f->-d<j>'."""
    return M._name(f"E193l-{label[len('E193f-'):] if label.startswith('E193f-') else label}-d{int(j)}")


def _gain_profiles(label: str, cell: str, gains: np.ndarray) -> str:
    """A gated point's profile files ('<label>-<site>', the cell's sites; this experiment's profiles/) and their JSON."""
    profs = {}
    for site, sc in M.gains_by_site(np.asarray(gains, dtype=float)).items():
        if site not in CELLS[cell]:
            continue
        name = f'{label}-{site}'
        _, sha = write_profile(name, site, sc)
        profs[site] = [name, sha]
    return json.dumps(profs)


def gate_rows(gate: str, choice: Mapping) -> Tuple[List[dict], dict]:
    """A gate's reads from its choice (writes the draws' profile files) and its record's additions: the label draws'
    seeds and correlations per point; nothing for a closed gate."""
    rows: List[dict] = []
    extra: dict = {}
    if gate == 'part_g_panels':
        if choice.get('open'):
            rows = [dict(_row(GATED, 'arm', G_CONTEXT, arm, pn, w, arm=arm, half='all'), gate=gate)
                    for arm in G_ARMS for pn in G_PANELS for w in ALL_WIRINGS]
        return rows, extra
    chosen = []
    for p in choice.get('chosen') or []:
        p = dict(p)
        if gate == 'label_draws':
            draws = M.label_draws(label_gains(p['label']), len(M.free_glomeruli()))
            p['draws'] = []
            for j, d in enumerate(draws, 1):
                lab = draw_label(p['label'], j)
                prof = _gain_profiles(lab, p['cell'], d['gains'])
                rows += [dict(_row(GATED, 'draw', FAMILY, lab, pn, w, cell=p['cell'], fit=p['fit'], half='held',
                                   profiles=prof, point=p['label']), gate=gate)
                         for pn in DRAW_PANELS for w in T_WIRINGS]
                p['draws'].append(dict(label=lab, seed=d['seed'], r=d['r']))
        else:
            prof = label_profiles(p['label'])
            rows += [dict(_row(GATED, 'fitted', FITTED, p['label'], pn, w, cell=p['cell'], fit=p['fit'], half='all',
                              profiles=prof, point=p['role']), gate=gate)
                     for pn in FITTED_PANELS for w in ALL_WIRINGS]
        chosen.append(p)
    extra['chosen'] = chosen
    return rows, extra


def part_gates(log=print) -> dict:
    """Lists the gated reads (no simulation; under the committed lock with amendment p2b) from score.json's gate inputs
    (`part_score` first): each gate once its inputs are complete (`gate_choice`), its rows appended to
    read_list_gated.csv and its record (the rule, the choice, its rows by tag, when) to gates.json, written first so
    that `check_listed` finds them; a gate decided before is kept as it is. One process at a time (the advance's
    guard)."""
    lock = require_lock()
    if PIECE2B_KEY not in lock:
        raise RuntimeError('amendment p2b is not in the lock (--part amend-p2b, commit it, --part copy-lock)')
    sc = _read_json(out_dir() / SCORE_FILE)
    if not sc.get('gate_inputs'):
        raise FileNotFoundError('score.json has no gate inputs: run --part score first')
    with _Guard():
        rec = _read_json(gates_path()) or dict(gates={})
        rec.setdefault('gates', {})
        new: List[dict] = []
        for g in GATE_ORDER:
            if g in rec['gates']:
                continue
            ch = gate_choice(g, sc['gate_inputs'])
            if ch is None:
                continue
            rows, extra = gate_rows(g, ch)
            rec['gates'][g] = _js(dict(ch, **extra, rule=GATE_RULES[g], score_time=sc.get('time'),
                                       rows={r['tag']: {k: r.get(k, '') for k in GATE_ROW_KEYS} for r in rows},
                                       n_rows=len(rows), listed=_now(), host=_host(), lock_sha256=lock['sha256']))
            new += rows
            log(f"E193 gate {g}: {len(rows)} reads" + (f" for {[p['label'] for p in extra.get('chosen') or []]}"
                                                       if g != 'part_g_panels' else f" (open {ch.get('open')})"))
        rec.update(time=_now(), host=_host(), lock_sha256=lock['sha256'])
        _write_json(gates_path(), rec)
        rl = append_reads(new)
        check_listed(rl, lock)
    log(f"E193 gates: {sorted(rec['gates'])} decided; {int((rl['wave'] == GATED).sum())} gated reads listed")
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables (no simulation)

WRITEUP_VIEWS = 'writeup_views_all8.csv'
WRITEUP_STAGES = 'writeup_stages_T.csv'
WRITEUP_PANELS = 'writeup_panels.csv'
WRITEUP_PANELS_SUMMARY = 'writeup_panels_summary.csv'
WRITEUP_APL16 = 'writeup_apl16.csv'
WRITEUP_PROFILES = 'writeup_profiles.csv'
WRITEUP_JSON = 'writeup.json'


def writeup_names(sc: Mapping) -> Dict[str, Tuple[str, str]]:
    """The write-up's names (pure on score.json): every point read on T ('F-<label>'), each point at the fitted model
    ('A1-<label>'), part G's arm and its base."""
    out = {f'{FAMILY}-{p["label"]}': (FAMILY, p['label']) for p in sc.get('points') or [] if p.get('t_read')}
    out.update({str(r['name']): (FITTED, str(r['label'])) for r in sc.get('fitted_model') or []})
    out.update({f'{G_CONTEXT}-{a}': (G_CONTEXT, a) for a in G_ARMS})
    return out


def profile_labels(sc: Mapping) -> List[Tuple[str, str]]:
    """(fit, label) of every fit's point of record and ridge point in score.json's cells, each label once (pure)."""
    out, seen = [], set()
    for fid, c in (sc.get('cells') or {}).items():
        for k in ('record', 'ridge'):
            lab = c.get(k)
            if isinstance(lab, str) and lab and lab not in seen:
                seen.add(lab)
                out.append((str(fid), lab))
    return out


def profile_rows(fit: str, label: str, gains: Mapping[str, Mapping[str, float]], free: Sequence[str],
                 tabs: Mapping[str, pd.DataFrame], counted: Mapping[str, Mapping[str, float]]) -> List[dict]:
    """A point's fitted gains by site against APL's counted synapses (pure; E190's `synapse_record` form, a description
    that chooses nothing). Per site with a gain: the number of free glomeruli, how many gains end at a bound (|log-gain|
    at E190's ln 4, the score's n_at_bound), the range of the log-gains, and their Pearson and Spearman correlations over
    the free glomeruli with the site's counted synapses: per claw in each calyx at a claw site (E190's SITE_SYNAPSE:
    KC->APL), the hemibrain's log counted weight per bouton otherwise (E190's counted_log: APL->bouton). One row per
    calyx, or one with no calyx where no count is on hand."""
    rows = []
    for site, sc in gains.items():
        x = pd.Series([float(sc.get(g, 0.0)) for g in free], index=list(free))
        base = dict(fit=fit, label=label, site=site, n_free=len(free),
                    n_at_bound=int((x.abs() >= M.S_MAX - 1e-9).sum()), log_gain_min=float(x.min()),
                    log_gain_max=float(x.max()))
        pairs = []
        if site in M.SITE_SYNAPSE:
            pairs = [(cal, t[M.SITE_SYNAPSE[site]].reindex(list(free))) for cal, t in tabs.items()]
        elif site in counted:
            pairs = [('hemibrain (log counted weight per bouton)',
                      pd.Series([counted[site].get(g, np.nan) for g in free], index=list(free), dtype=float))]
        got = False
        for cal, y in pairs:
            ok = y.notna()
            if ok.sum() > 2 and x[ok].std() > 0 and y[ok].std() > 0:
                rows.append(dict(base, calyx=cal, pearson=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                                 spearman=float(H.spearman(x[ok], y[ok])), n=int(ok.sum())))
                got = True
        if not got:
            rows.append(dict(base, calyx='', pearson=np.nan, spearman=np.nan, n=0))
    return rows


def profile_table(sc: Mapping) -> pd.DataFrame:
    """`profile_rows` of every point in `profile_labels` (its gains from the read list's profile files, `label_gains`),
    against E190's `synapse_tables` and its piece 2 amendment's counted_log; where those cannot be read, the error in
    'error' and no correlation."""
    free = M.free_glomeruli()
    err = ''
    try:
        tabs = M.synapse_tables()
        lk = M.require_lock(check_git=False)
        counted = ((lk.get(f'{M.AMENDMENT_PREFIX}{M.PIECE2_ID}') or {}).get('counted_cell') or {}).get(
            'counted_log') or {}
    except Exception as e:      # recorded; the comparison is a description
        tabs, counted, err = {}, {}, f'{type(e).__name__}: {e}'[:300]
    rows = []
    for fid, lab in profile_labels(sc):
        rows += profile_rows(fid, lab, M.gains_by_site(label_gains(lab), free), free, tabs, counted)
    df = pd.DataFrame(rows)
    if err:
        df['error'] = err
    return df


def part_writeup(log=print) -> dict:
    """The write-up's tables (no simulation), from the score of record (score.json, score_apl16.csv), in E191's and
    E192's form: for the names read on megamat on the eight wirings (`writeup_names`), every view of each megamat stage
    against all the flies beside the family's (E189's `writeup_views`; writeup_views_all8.csv) and E139's class with
    what decides it against the family and, for part G's arm its base and for a point at the fitted model the fitted
    model (E191's `guard_record`; writeup.json); megamat's stage error by stage on T against half b and half a for every
    name and the family (E189's `reading_scores`; writeup_stages_T.csv); every name's KC-soma error on the held-out
    panels by wiring, on strength and over every view (E136's `score_panels`; writeup_panels.csv) and their changes from
    the family or the fitted model (E192's `panel_summary`; writeup_panels_summary.csv); the bands and the APL effect
    of every name's APL16 reads by reading (E192's `apl16_summary`; writeup_apl16.csv); every fit's points' gains
    against APL's counted synapses, with how many end at a bound (`profile_table`; writeup_profiles.csv)."""
    sc = _read_json(out_dir() / SCORE_FILE)
    if not sc.get('letters'):
        raise RuntimeError('score.json is not written: run --part score first')
    t0 = time.time()
    require_lock(check_git=False)
    E189, F0 = M._e189(), M._e136()
    names = writeup_names(sc)
    loaders = {n: name_loader(c, lab) for n, (c, lab) in names.items()}
    a1 = any(c == FITTED for c, _ in names.values())
    if a1:
        loaders[FITTED_NAME] = Q.fitted_loader()
    gn, gb = f'{G_CONTEXT}-{Q.GAIN_ARM}', f'{G_CONTEXT}-{Q.LINEAR}'
    long, stage_rows, classes = [], [], {}
    with registered(loaders) as F:
        mega8 = [n for n in names if F.megamat_runs(n, list(ALL_WIRINGS), None) is not None]
        views = E189.writeup_views(F, mega8) if mega8 else pd.DataFrame()
        for n in mega8:
            c = dict(family=N.guard_record(F, n, ALL_WIRINGS))
            if n == gn and gb in mega8:
                c['base'] = N.guard_record(F, n, ALL_WIRINGS, gb)
            if names[n][0] == FITTED:
                c['fitted'] = N.guard_record(F, n, ALL_WIRINGS, FITTED_NAME)
            classes[n] = c
        for rd in ('T_b', 'T_a'):
            _, lv, _ = E189.reading_scores(F, [F0.FAMILY, *names] + ([FITTED_NAME] if a1 else []), rd)
            stage_rows += [dict(name=n, reading=rd, **x) for n, x in lv.items()]
        bases = [('family', F0.FAMILY)] + ([(FITTED_NAME, FITTED_NAME)] if a1 else [])
        for n, arm in bases + [(n, n) for n in names]:
            for vw, sel in (('strength', 'measure'), ('all', None)):
                pv = F.panel_values(F.score_panels(arm, views=sel, wirings=list(ALL_WIRINGS)), arm)
                long += [dict(name=n, key=Q.key_name(k), views=vw, wiring=w, error=e) for k, d in pv.items()
                         for w, e in d.items()]
    _write_csv(views, WRITEUP_VIEWS)
    _write_csv(pd.DataFrame(stage_rows), WRITEUP_STAGES)
    long = pd.DataFrame(long)
    _write_csv(long, WRITEUP_PANELS)
    _write_csv(Q.panel_summary(long), WRITEUP_PANELS_SUMMARY)
    p = out_dir() / APL16_ROWS
    apl = pd.read_csv(p) if p.exists() else pd.DataFrame()
    summ = Q.apl16_summary(apl.assign(name=apl['context'].astype(str) + '-' + apl['label'].astype(str))
                           if len(apl) else apl)
    _write_csv(summ, WRITEUP_APL16)
    prof = profile_table(sc)
    _write_csv(prof, WRITEUP_PROFILES)
    rec = dict(time=_now(), host=_host(), lock_sha256=sc.get('lock_sha256'), score_time=sc.get('time'),
               names=sorted(names), read_all8=mega8, classes=classes,
               files=[WRITEUP_VIEWS, WRITEUP_STAGES, WRITEUP_PANELS, WRITEUP_PANELS_SUMMARY, WRITEUP_APL16,
                      WRITEUP_PROFILES],
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / WRITEUP_JSON, rec)
    log(f"E193 write-up: {len(views)} view rows, {len(stage_rows)} stage rows, {len(long)} panel errors, "
        f"{len(summ)} APL16 summary rows, {len(prof)} profile rows; E139's classes "
        f"{ {n: c['family'].get('cls') for n, c in classes.items()} }; {rec['seconds']:.0f} s")
    return rec


VARIANT_READ_COLUMNS: Tuple[str, ...] = M.VARIANT_READ_COLUMNS


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (E192's `write_variants`): one row per read
    the archive holds (read/<tag>_run.json) with its listed read (wave, kind, cell, site, glomerulus, fit, stepno,
    candidate, size, point, fold, gate, profiles), the breadth exponent, the arm's olfsysm form, the hold, the start run,
    and VARIANT_READ_COLUMNS from the tag's row of the reads. A run with no row in the reads or the list is refused (no
    simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rl = read_list().set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        context, label, panel, wiring = parse_tag(tag)
        form = d.get('form') or {}
        r = dict(tag=tag, variant=tag, context=context, label=label, panel=panel, wiring=wiring,
                 **{k: lr[k] for k in ('wave', 'kind', 'cell', 'site', 'glomerulus', 'fit', 'stepno', 'candidate',
                                       'size', 'point', 'fold', 'gate', 'arm', 'profiles')},
                 start=FITTED if context == FITTED else FAMILY, exponent=Q.D_CONTEXTS[G_CONTEXT]['exponent'] if context == G_CONTEXT else Q.FAMILY_EXP,
                 hold_form=d.get('hold_form'), apl_bracket=json.dumps(d.get('apl_bracket')),
                 start_run=d.get('start_run'), subdir='read', model=d.get('model'), reading=d.get('reading', 'read'),
                 apl_inh_divisive=form.get('apl_inh_divisive'), bouton_inh_divisive=form.get('bouton_inh_divisive'))
        if context == G_CONTEXT:
            r['kind_words'] = (f"{Q.ARM_WORDS[label]} in {Q.D_CONTEXT_WORDS[context]}; on the {panel} input, wiring "
                               f"{wiring}, held at the start run {r['start_run']}'s counts")
        else:
            r['kind_words'] = (f"{label} (raw log-gains by glomerulus at "
                               f"{', '.join(json.loads(lr['profiles'] or '{}')) or 'no site'}) "
                               f"{'at the fitted model' if context == FITTED else 'in the unrefitted family'}; on the "
                               f"{panel} input, wiring {wiring}, held at the start run {r['start_run']}'s counts")
        for c in VARIANT_READ_COLUMNS:
            r[c] = row.get(c) if c in row.index else None
        r.update(host=row.get('host'), lane=row.get('lane'), time=row.get('time'), lock_sha256=row.get('lock_sha256'),
                 queue_commit=row.get('queue_commit'), pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the list: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


# ---------------------------------------------------------------------------
# the lock

DEFINITIONS: Dict[str, str] = {
    'loss': ("the three-panel loss: E158's joint loss (its `loss`, form 'joint'), unchanged: the root mean square of "
             "three terms, megamat's stage error (the root mean square of its four stages' errors), validation2's six "
             "flies' KC-soma error and the APL16 somata's term (the root mean square of APL on and APL off), each on "
             "strength by odor in one-fly units; with APL off these gains change nothing, so that reading stays near "
             "its base"),
    'flies': ("half a of each panel is fitted and half b is read, by E158's halves: megamat's E136's (E148's "
              "e136_halves), the APL16 recordings' E134's first paired split (the control flies' half with APL on and "
              "the TNT flies' half with APL off, read together), validation2's six by Remy's two recording groups "
              "(E158's ruling N1: half a the group with the six's first fly)"),
    'reading': ("each half by its own reading (E158's N11 'own'): the model's runs read with the half's flies setting "
                "the curve and the noise, the half's mean in all the flies' one-fly units; S's (or T's) mean views of "
                "the wirings (E158's N12 'common'; E184's s_mean); megamat's entries E184's read_entries against E136's "
                "halves ('fit' a, 'held' b); the panels' this script's panel_entries"),
    'cells': ("Pb, one gain per free glomerulus at APL->bouton (36); Pk, the same at KC->APL by the claws' glomeruli "
              "(36); Pbk, both sites (72). The free glomeruli (E184's 36), the bounds (x4 and x1/4), the candidates "
              "(ridge and free), the sizes (0.5, 1, 2), the steps (at most three) and the secant update are E190's"),
    'maps': ("E184's form: each free glomerulus at x2 (log-gain ln 2) on the hemibrain wiring and M1, on the "
             "validation2 and the APL16 inputs, held at the family's two response counts on that panel; megamat's two "
             "maps are on hand (E184's at APL->bouton, E190's at KC->APL), read again from nothing; no second map at "
             "E184's sparse point (Tom, 2026-12-14 22:42)"),
    'hold': ("E184's panel path (E190's hold_and_run: E184's hold_and_run_panel off megamat, E183's hold_and_run on "
             "megamat): every read holds the family's two response counts on its own panel (E161's hold_arm); part G "
             "E191's hold_and_run_arm at E192's context Fk0p5 (the gain with E136's wider bracket of the tied APL factor)"),
    'folds': ("four: megamat's are E184's (its fold_odors at seed 184); the other 17 odors (validation2's six's 15, and "
              "the APL16 panel's -aPine and euc) are dealt among them by a seeded draw (deal_folds at seed 193); an "
              "odor is left out by name in every panel that has it, so paa and B-myr leave validation2 and the APL16 "
              "panel together, and megamat's twelve leave megamat and the APL16 panel together"),
    'share_kept': ("E190's, on the three-panel loss: the folds' pooled fall on their own odors' entries over the first "
                   "step's fall on those entries"),
    'bars': ("megamat 0.020; validation2 0.038; the control mixtures 0.027; the APL16 somata 0.051 with APL on and "
             "0.090 off; the three-panel loss's bar the family's spread over its eight wirings (step 0 writes it)"),
    'budget': "1,560 reads at most, part I's five included",
    'part_g': ("the gain at the claws (olfsysm's apl_inh_divisive, E191's D-c) at breadth weighting 0.5 (E192's context "
               "Fk0p5) and its base (linear APL in the same context), on S, megamat; its panels (48) are gated"),
}
CLASSES: Dict[str, str] = {
    'change': 'a change is from the family on the same wirings and flies',
    'falls_where_fitted': "the three-panel loss on S against the fit halves is lower by more than its bar",
    'holds_on_T': ("the three-panel loss on T is lower against the held-out halves by more than its bar and twice its "
                   "standard error, and likewise against the fit halves"),
    'holds_on_odors_left_out': 'the share kept is at least 0.5',
    'megamat_improves': ("megamat's stage error on T is lower against both halves by more than 0.020 and twice its "
                         "standard error; E139's class on the eight wirings is 'improves', and no megamat stage is "
                         "worse beyond its spread"),
    'no_term_pays': ("on T against the held-out halves, neither validation2's nor the APL16 somata's error is worse "
                     "beyond its bar; the control mixtures on the eight wirings are not worse beyond 0.027, and every "
                     "band is kept"),
    'by_glomerulus_beyond_permuted': "E190's 'specific' and 'beyond permuted', on the three-panel loss",
    'share_rises': ("a cell's share kept is above megamat's own fit's at the same cell by more than 0.25 (megamat's "
                    "-0.34 at APL->bouton, 0.32 at KC->APL and step 5's at both)"),
    'megamat_pays': ("read at Pb and Pk: megamat's fall on T against half b at the cell's point is under half of "
                     "megamat's own fit's there (0.042 at APL->bouton, 0.026 at KC->APL)"),
    'aas_alone': "E184's: the fall is inside the bar with aa's entry left out",
    'part_g': "E191's 'falls', E139's class, E192's 'keeps the panels'",
    'near_tie': 'a class whose margin is inside twice its standard error: named, it turns no letter',
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies; the others beside',
    'z': 'An identity fails (1 in 30). It stops.',
    'a': ("A cell holds on odors left out and on T (1 in 12). It goes to Tom and Yang with its label draws, its "
          "permuted fits and its read at the fitted model. The score says whether megamat improves and no term pays "
          "(both: 1 in 20). No base is named."),
    'b': ('The odors given (1 in 2). A cell falls where fitted and holds on T, and no such cell keeps half its fall on '
          'odors left out.'),
    'c': 'Where fitted only (1 in 6). Cells fall where fitted and none holds on T.',
    'd': 'No cell falls where fitted (1 in 5). No one profile serves the three panels, even on the odors it was given.',
    'e': 'The share rises with the odors (1 in 4). A lead: the odors on hand are then the limit.',
    'f': 'Megamat pays for the panels (1 in 2).',
    'g': "A megamat fall of record is aa's alone (1 in 4). A lead.",
    'h': ('The gain at the claws at weighting 0.5 falls on S (1 in 2), inside the guard (1 in 6), and keeps the panels '
          '(1 in 12).'),
    'i': 'A realism flag on an APL16 read (1 in 6).',
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read, with any flag posted as 'Realism flag:'. The loss holds the APL16 somata's "
    "strength by odor, which response rate rho also reads, so that band is no independent check of a fitted point.",
    "Megamat's response rate is held at the family's 0.0915 (the flies' 0.0915).",
    "Hard to defend, named in advance: 36 to 72 fitted gains with no measured correlate (megamat's follow no counted "
    "synapses, Pearson r -0.40 to +0.15), and gains that end at their bound.",
    "Part G: a breadth weighting that still spans about 13-fold, and a gain that stands for shunting at the claw; with "
    "it the boutons' share of APL's inhibition is 0.37, against its base's 0.74 (the connectome's synapses 0.105).",
    "Concentrations: megamat is at 10^-3 on both sides, and no megamat number involves paa, euc or -aPine. Every APL16 "
    "read does, and so do the three-panel loss, its folds and every class built on them: their model input is the ORN "
    "data within 1 log10 unit of the flies' concentrations. paa is at 10^-4 in validation2 and at 10^-3 in the APL16 "
    "panel, and a fold leaves it out of both.",
)
STATEMENTS: Tuple[str, ...] = (
    "A map read is E190's point_weights of its profile file (this experiment's profiles/, E190's format, the same "
    "scores as E184's and E190's megamat map files: checked in the lock) in the family and E190's hold_and_run on its "
    "panel (E184's hold_and_run_panel off megamat), unchanged; saved in this experiment's folders.",
    "A part G read is E192's d_weights at Fk0p5 and E191's hold_and_run_arm from the family's start, unchanged.",
    "Part I (keyed by this lock's sha256), five reads on P3: 'Fmegamat', 'Fvalidation2' and 'Fapl16', every score 0 at "
    "all five sites in the family on the panel against E171's start of F on it (the family's saved run); 'B', "
    "megamat's APL->bouton point E190f-aplbouton-s2-free-x0p5 (E190's files by their sha256) against E190's saved read "
    "F-E190f-aplbouton-s2-free-x0p5_megamat_P3; 'G', Fk0p5 with the gain at the claws against E192's saved read "
    "Fk0p5-D-c_megamat_P3. Each passes with 0 differing spike counts and responses with APL on and off.",
    "Every read waits on part I exact (outcome (z) when one fails) and on the identities of record it stands on: "
    "E183's panel identity for the family on validation2 and the APL16 input; E191's part I for part G.",
    "The read list holds the lock's planned reads (piece 1: the maps and part G) and, from piece 2's --part advance, "
    "the fits' reads; nothing is listed past the cap (1,555 listed, 1,560 with part I) or a wave's budget.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='fold_deal', point="'dealt among them by a seeded draw in the lock'",
         chosen=("the 17 other odors (validation2's six's 15, -aPine and euc), sorted, permuted by "
                 "np.random.default_rng(193), dealt in turn, each to the fold with the fewest odors so far (the lower "
                 "index on a tie), onto E184's megamat folds (sizes 5, 4, 4, 4); 34 odors in folds of 8 to 9"),
         why="the entry names a seeded draw, not the draw"),
    dict(id='three_panel_bar', point="'the family's spread over its eight wirings'",
         chosen=("the SD (ddof 1) over the eight wirings of the family's three-panel loss of each wiring's own views "
                 "against the held-out halves (E184's spread's form, on half b)"),
         why="the entry names the spread, not the half"),
    dict(id='panel_reading', point="the panels' entries by half",
         chosen=("E158's reading (N11 'own', N12 'common'): validation2's six through E151's read_population with the "
                 "half's flies and set k's reference; the APL16 somata with E134's first paired split's halves of the "
                 "control flies (APL on) and the TNT flies (APL off) read together, each against E152's "
                 "heldout_reference; the strength parts E152's restrict 'own' on the whole panel; the half's mean in "
                 "all the flies' one-fly unit; S's mean views the mean of each wiring's entries"),
         why="E158's loss is the entry's; its reading is spread over E151, E152 and E158"),
    dict(id='map_order', point="'APL->bouton first, then KC->APL, and within each the APL16 input first'",
         chosen=("within an input the 36 free glomeruli in E184's lock's order, each on the hemibrain wiring then M1; "
                 "part G's 8 after the maps, linear then the gain, S in E190's order"),
         why="the entry's order; a lane reads the list forward or from its far end"),
    dict(id='map_profiles', point="the maps' profile files",
         chosen=("this experiment's own files (E193m-<site>-<glomerulus>-x2) with E190's format and scores (log-gain "
                 "ln 2 at the site); the lock records their sha256 and that their scores equal E184's and E190's "
                 "megamat map files'"),
         why="no file of another experiment is written"),
    dict(id='kcapl_point', point="megamat's fit at KC->APL",
         chosen="E190f-kcapl-s2-free-x2, E190's point of record at KC->APL (score_points 'record')",
         why="the entry names the fit, not the label"),
    dict(id='megamat_points_on_panels', point="'megamat's points on the three-panel loss' (step 0)",
         chosen=("J and B, whose panel reads at the family are E192's P1 on the eight wirings; K (KC->APL) has no panel "
                 "read and is given on megamat alone"),
         why="E192 read J and B only"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E193's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E193\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E193')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'kind', 'cell', 'site', 'glomerulus', 'context', 'label', 'arm', 'panel',
                              'wiring', 'half', 'profiles')


def map_files_record(rows: Sequence[Mapping]) -> dict:
    """The maps' profile files: per site, whether every file's scores equal megamat's map file of the same glomerulus
    (E184's at APL->bouton, E190's at KC->APL), with the files' sha256."""
    E184 = M._e184()
    out = {}
    for site in MAP_SITES:
        same, files = [], {}
        for g in M.free_glomeruli():
            mine = M._e183().load_profile(map_label(site, g), site, root=profiles_dir())
            if site == M.E184_SITE:
                nm, root = E184.map_profile_name(site, g, MAP_DOSE), E184.profiles_dir()
            else:
                nm, root = M.map_label(site, g), M.profiles_dir()
            theirs = M._e183().load_profile(nm, site, root=root)
            same.append(bool(mine.sort_index().equals(theirs.sort_index())))
            files[g] = dict(file=map_label(site, g), sha256=_sha256_file(profiles_dir() / f'{map_label(site, g)}.csv'),
                            megamat_file=nm, megamat_sha256=_sha256_file(root / f'{nm}.csv'))
        out[site] = dict(all_equal=bool(all(same)), files=files)
    return out


def lock_contents() -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the cells, the free
    glomeruli, the readings, halves, folds and bars, the waves with their budgets and piece 1's planned reads (the maps'
    profile files by their sha256), part I, the classes, the outcomes, realism, STATEMENTS and OPEN_POINTS, with the
    other experiments' locks' sha256."""
    from experiments import E158_calyx_released_panels as G
    from experiments import E161_kc_specific_gains as E161
    from experiments import E171_oracle_coresponders_stages as E171
    E184 = M._e184()
    lk190 = M.require_lock(check_git=False)
    lk191 = N.require_lock(check_git=False)
    lk192 = Q.require_lock(check_git=False)
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    planned = planned_rows(write=True)
    od = panel_odors()
    fl = folds()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        cells={c: dict(sites=list(s), words=CELL_WORDS[c]) for c, s in CELLS.items()},
        free_glomeruli=M.free_glomeruli(),
        e190_solver=dict(s_max=M.S_MAX, step_sizes=list(M.STEP_SIZES), candidates=list(M.CANDIDATES),
                         free_ratio=M.FREE_RATIO, max_steps=M.MAX_STEPS, min_step_fall=M.MIN_STEP_FALL,
                         perm_max_steps=M.PERM_MAX_STEPS, n_label_draws=M.N_LABEL_DRAWS,
                         label_first_seed=M.LABEL_FIRST_SEED, draw_band=M.DRAW_BAND),
        megamat_points=dict(MEGAMAT_POINTS), megamat_point_cells=dict(MEGAMAT_POINT_CELLS),
        megamat_shares=dict(MEGAMAT_SHARES),
        readings=dict(all=list(READINGS), terms={t: list(r) for t, r in TERM_READINGS.items()},
                      strength_parts=list(STRENGTH_PARTS)),
        halves={r: {h: list(half_indices(r, h)) for h in HALVES} for r in READINGS},
        half_flies={r: {h: list(half_flies(r, h)) for h in HALVES} for r in (V2_READING,) + APL16_READINGS},
        e158=dict(rulings={k: G.RULINGS[k] for k in ('N1', 'N11', 'N12')}, lock_sha256=_sha256_file(G.LOCK_COPY)),
        odors=od, other_odors=other_odors(od), megamat_folds=megamat_folds(),
        folds=dict(folds=fl, seed=OTHER_FOLD_SEED, megamat_seed=E184.FOLD_SEED, sizes=[len(f) for f in fl]),
        bars=dict(megamat=BAR, se_times=SE_TIMES, panels=PANEL_BARS, stages=M.STAGE_BARS, kiwi_spread=KIWI_SPREAD,
                  three_panel='the family\'s spread over its eight wirings (step 0)'),
        part_g=dict(context=G_CONTEXT, arms=list(G_ARMS), record=Q.d_context_record(G_CONTEXT),
                    arm_words={a: Q.ARM_WORDS[a] for a in G_ARMS}),
        hold=dict(maps="E190's hold_and_run (E184's hold_and_run_panel off megamat)",
                  part_g="E191's hold_and_run_arm from E171's start of F", form=E161.HOLD_FORM,
                  **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF, gain_apl_bracket=list(N.GAIN_APL_BRACKET),
                  targets="the start run's own two response counts (E161's family_counts)",
                  start="E171's start_of('F', wiring, panel)", start_panels=list(E171.BASES[FAMILY].panels)),
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS), maps=list(MAP_WIRINGS), identity=IDENTITY_WIRING),
        waves=WAVES, budget=BUDGET, read_cap=READ_CAP, n_identity_reads=N_IDENTITY_READS, gate_budgets=GATE_BUDGETS,
        reads=dict(planned=[{k: r.get(k, '') for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in ('M', 'G')},
                   maps=map_files_record(planned)),
        identities=dict(wiring=IDENTITY_WIRING, which=list(IDENTITIES),
                        criterion="0 differing spike counts and responses with APL on and off (the entry's)",
                        b_against=M.read_tag(FAMILY, MEGAMAT_POINTS['B'], PANEL, IDENTITY_WIRING),
                        b_profiles={s: list(v) for s, v in Q.e190_profiles(MEGAMAT_POINTS['B']).items()},
                        g_against=Q.read_tag(G_CONTEXT, Q.GAIN_ARM, PANEL, IDENTITY_WIRING)),
        classes=CLASSES, outcomes=OUTCOMES, realism=list(REALISM), statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS),
        locks=dict(e190=lk190['sha256'], e191=lk191['sha256'], e192=lk192['sha256'],
                   e184=_sha256_file(E184.LOCK_COPY), e171=_sha256_file(E171.LOCK_COPY),
                   e161=_sha256_file(E161.LOCK_PATH), e158=_sha256_file(G.LOCK_COPY)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E193_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}; amend it instead')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(_js(rec), indent=1) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E193_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's `amended_from`).
    PermissionError otherwise. Its sha256 in 'sha256', the shared copy's in 'results_sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    mine = LOCK_COPY.read_text()
    if not lock_path().exists() or not M.amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended')
    lock = json.loads(mine)
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'amend-p2', 'amend-p2b', 'copy-lock', 'step0', 'identity', 'plan', 'list',
                             'read', 'advance', 'score', 'gates', 'writeup', 'variants'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES), choices=IDENTITIES,
                    help="--part identity: which (part I's five by default)")
    ap.add_argument('--step0', nargs='*', default=['reader', 'record', 'falls', 'points'],
                    choices=('reader', 'record', 'falls', 'points'))
    ap.add_argument('--waves', nargs='*', default=None, help='--part read: only these waves')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'amend-p2':
        if PIECE2_KEY in require_lock():
            raise SystemExit("piece 2's amendment is in the lock already")
        write_amendment(piece2_amendment())
        print(f'{LOCK_COPY.name}: amendment {PIECE2_ID} written, sha256 {_sha256_file(LOCK_COPY)} (commit it, then '
              f'--part copy-lock, before --part advance)', flush=True)
    elif a.part == 'amend-p2b':
        lk = require_lock()
        if PIECE2_KEY not in lk:
            raise SystemExit("piece 2's amendment is not in the lock")
        if PIECE2B_KEY in lk:
            raise SystemExit('amendment p2b is in the lock already')
        write_amendment(piece2b_amendment())
        print(f'{LOCK_COPY.name}: amendment {PIECE2B_ID} written, sha256 {_sha256_file(LOCK_COPY)} (commit it, then '
              f'--part copy-lock, before --part gates)', flush=True)
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0(parts=a.step0)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') or (rec.get(k) or {}).get('error') for k in bad]}")
    elif a.part == 'plan':
        part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'advance':
        part_advance()
    elif a.part == 'score':
        part_score()
    elif a.part == 'gates':
        part_gates()
    elif a.part == 'writeup':
        part_writeup()
    elif a.part == 'variants':
        print(f'E193 variants.csv: {len(write_variants())} runs', flush=True)
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves)


if __name__ == '__main__':
    main()

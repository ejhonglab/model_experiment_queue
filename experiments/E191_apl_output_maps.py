#!/usr/bin/env python3
"""E191, nonlinear maps from APL's activity to its inhibition, under one APL and in the calyx's compartments
(experiment_priorities.md E191; planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-18 17:54;
moved in by atlas 2026-12-18 18:24 as second, directly behind E190, on Tom's answers of 2026-12-18 in atlas's
terminal: "Yes, second", and "Yes, add it" for the olfsysm option). No input factor; only Pratyush's hemibrain.

An arm is a map at a site in a context (`ARMS`, `CONTEXTS`). The maps: D, a gain (olfsysm's `apl_inh_divisive` at the
claws, `bouton_inh_divisive` at the boutons, set on the built model as E92 set them, no olfsysm change); P2, P4, H and S,
a curve on each APL unit's potential A before its weights (olfsysm's `apl_curve_*` option, off by default, piece O):
with a = A / ref, what a claw or bouton receives is ref * g(a), g(a) = a^n (P2, P4), 4 a^4 / ... (H: n 4, ceiling 2),
a / (0.5 + 0.5 a) (S: n 1, ceiling 2), each g(1) = 1, so the mean unit at the mean odor starts where linear APL has it.
The reference ref is the mean of the context's base potentials over units, megamat's odors and the response window, on
the same wiring, from the base's saved run (`reference`). The sites: c (APL->claw), b (APL->bouton), cb (both).

The contexts: one APL ('F', the unrefitted family); E190's compartments ZH2, ZR3, ZQ4, ZC12 and ZK64 (amendment a2's
partitions, by their sha256 in E190's lock, through a2's compartment path); L0 (the 529 arbor units, uncoupled) and G
(one unit per glomerulus), E187's; at the fitted model under one APL ('A1'); without the breadth weighting under one APL
('K0', E161's K0) and in L0 ('K0L0', K0's weights in L0's units). Every read holds its start run's two response counts
(E139's hold, E161's `hold_arm`; the gains with E136's wider range for the tied factor, `GAIN_APL_BRACKET`), from the
context's start (the family's saved megamat run for F, L0, G and the compartments; E171's starts for A1 and K0), with
E162's APL-off check in a local context, both conditions run with every stage saved and the claws read as olfsysm forms
them (under one APL E90's reader, E136's divisive one with D at the claws; with units kcq.apl_units' reader, which
follows the run's form; in G E185's factored reader, made to follow it, `GChannelReader`), which must give the hold's
outputs exactly. Nothing here changes E190's, E187's or E183's code: the steps are theirs, put together with the map set
in between (`hold_and_run_arm`), and part I checks the path with every map off against the saved bases.

The reads are listed in results/E191_apl_output_maps/read_list.csv (E190's form, a folder of its own, so that E190's
lanes never see them), taken by claims (claims/<tag>/), and a lane takes E191's rows only when E190 lists none open to
its lanes (`e190_open`; a lane then exits with EXIT_WAIT_E190, or waits with --wait-e190). Rows that need the olfsysm
option are listed only by piece B, and gated in code until the option's build is installed (`option_built`).

Waves (the entry's Design): step 0 (no simulation, `part_step0`); part I (`part_identity`: four reads now, the path with
every map off against the family's saved megamat run, L0's saved base and ZQ4's saved base, and the gain at the claws at
E136's saved point against E136's saved read; beside, `clawsD`, the units' reader under both gains against olfsysm's
own claws on two odors; four more with the option, piece B); wave D (the three gains in the eight contexts on T, 96);
wave M (the curves, 384, piece B); wave F (the 15 arms at the fitted model, 60; its 12 gain reads now); wave K (P4-c,
H-c and D-c in K0 and K0L0 with K0L0's base, 28; its 12 reads without the option now); wave A (the APL16 input, 24,
piece B); the gated reads (at most 257, piece B). The cap: 860.

Parts (CLI `--part`): lock; step0; identity [--which ...]; plan; list; read --lane <host>-<n> [--reverse]
[--max-rss-gb G] [--wait-e190 MIN].

Outputs: results/E191_apl_output_maps/ (lock.json, read_list.csv, identity_P3.json, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, step0*.{json,csv}, unit_potentials/); runs in
outputs/E191_apl_output_maps/read/ and the archive's data/model_outputs/E191_apl_output_maps/read/ (E134's step-3
layout, with <tag>_factors.parquet, <tag>_boutons.parquet and, in a local context, <tag>_unit_potentials.parquet).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E191_apl_output_maps --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E191_apl_output_maps --part step0     # no simulation
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E191_apl_output_maps --part identity
    ./venv/bin/python -u -m experiments.E191_apl_output_maps --part plan      # no simulation
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E191_apl_output_maps --part read --lane <host>-<n> [--reverse] \\
        [--max-rss-gb 10]
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import re
import sys
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from kcq import apl_units as AU
from kcq import harness as H

EXPERIMENT = 'E191_apl_output_maps'
SCRIPT = 'experiments/E191_apl_output_maps.py'
LOCK_COPY = H.HERE / 'experiments' / 'E191_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-18 17:54'
CANONICAL_NAME = "nonlinear maps from APL's activity to its inhibition, under one APL and in the calyx's compartments"
ENTRY = ("experiment_priorities.md item E191 (planned by " + PLANNER + "; moved in by atlas 2026-12-18 18:24 as second, "
         "directly behind E190, on Tom's answers of 2026-12-18 in atlas's terminal and his ruling of 2026-12-14 11:20)")
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
APL16 = 'apl16'
IDENTITY_WIRING = 'P3'
EXIT_RESTART = 75
EXIT_WAIT_E190 = 76
DEFAULT_MAX_RSS_GB = 16.0
READ_CAP = 860
BAR = M.BAR
SE_TIMES = M.SE_TIMES
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS

# ---------------------------------------------------------------------------
# the maps, the sites and the arms

# a curve's numbers (olfsysm's mp.kc.apl_curve_n, apl_curve_ceiling in units of the reference, apl_curve_thr); the
# gain D has none
CURVES: Dict[str, Dict[str, float]] = {
    'P2': dict(n=2.0, ceiling=float('inf'), thr=0.0),
    'P4': dict(n=4.0, ceiling=float('inf'), thr=0.0),
    'H': dict(n=4.0, ceiling=2.0, thr=0.0),
    'S': dict(n=1.0, ceiling=2.0, thr=0.0),
}
GAIN = 'D'
MAPS: Tuple[str, ...] = ('P2', 'P4', 'H', 'S', GAIN)
MAP_WORDS: Dict[str, str] = {
    'P2': 'cooperative release: the reference times a^2',
    'P4': 'cooperative release: the reference times a^4',
    'H': 'cooperative release with a ceiling: the reference times a^4 / (0.5 + 0.5 a^4) (n 4, ceiling 2)',
    'S': 'saturating release: the reference times a / (0.5 + 0.5 a) (n 1, ceiling 2)',
    'D': "a gain: the drive divided by 1 plus the linear inhibition (olfsysm's divisive forms)",
}
SITES: Tuple[str, ...] = ('c', 'b', 'cb')
SITE_WORDS: Dict[str, str] = {'c': 'at the claws (APL->claw)', 'b': 'at the boutons (APL->bouton)',
                              'cb': 'at the claws and at the boutons'}
# a site's olfsysm switches: the gain's E92 form, the curve's mp.kc switches
GAIN_FORM: Dict[str, str] = {'c': 'div', 'b': 'bdiv', 'cb': 'both'}
CURVE_SWITCHES: Dict[str, Tuple[str, ...]] = {'c': ('apl_curve_claws',), 'b': ('apl_curve_boutons',),
                                              'cb': ('apl_curve_claws', 'apl_curve_boutons')}
LINEAR = 'base'      # a context's linear read with no map (its base)


def arm_name(map_: str, site: str) -> str:
    """'<map>-<site>', e.g. 'P4-c', 'D-cb'."""
    if map_ not in MAPS or site not in SITES:
        raise ValueError(f'{map_=} {site=}')
    return f'{map_}-{site}'


ARMS: Tuple[str, ...] = tuple(arm_name(m, s) for m in MAPS for s in SITES)
GAIN_ARMS: Tuple[str, ...] = tuple(arm_name(GAIN, s) for s in SITES)
CURVE_ARMS: Tuple[str, ...] = tuple(a for a in ARMS if a not in GAIN_ARMS)


def parse_arm(arm: str) -> Tuple[str, str]:
    """(map, site) of an arm; (LINEAR, '') for a base."""
    if arm == LINEAR:
        return LINEAR, ''
    m, _, s = str(arm).partition('-')
    if arm_name(m, s) != arm:
        raise ValueError(f'{arm=}')
    return m, s


def is_gain(arm: str) -> bool:
    return parse_arm(arm)[0] == GAIN


def needs_option(arm: str) -> bool:
    """Whether an arm needs olfsysm's curve option (every map but the gain and the base)."""
    return parse_arm(arm)[0] in CURVES


# ---------------------------------------------------------------------------
# the contexts

ONE = 'F'
Z_READ: Tuple[str, ...] = ('ZH2', 'ZR3', 'ZQ4', 'ZC12', 'ZK64')
# waves D and M: one APL, the compartments, L0 and G, in the entry's order
CONTEXTS: Tuple[str, ...] = (ONE,) + Z_READ + ('L0', 'G')
FITTED = 'A1'
K0 = 'K0'
K0L0 = 'K0L0'
ALL_CONTEXTS: Tuple[str, ...] = CONTEXTS + (FITTED, K0, K0L0)
# each context's start (E171's base: its saved run and parameters) and kind of build
CONTEXT_START: Dict[str, str] = dict({c: 'F' for c in CONTEXTS}, **{FITTED: 'A1', K0: 'K', K0L0: 'K'})
CONTEXT_KIND: Dict[str, str] = dict({ONE: 'one', FITTED: 'one', K0: 'one', 'L0': 'units', K0L0: 'units',
                                     'G': 'channels'}, **{z: 'zone' for z in Z_READ})
LOCAL: Tuple[str, ...] = tuple(c for c in ALL_CONTEXTS if CONTEXT_KIND[c] != 'one')
CONTEXT_WORDS: Dict[str, str] = {
    ONE: "the unrefitted family under one APL (E183's build, E161's hold)",
    'ZH2': M.CONTEXT_WORDS['ZH2'], 'ZR3': M.CONTEXT_WORDS['ZR3'], 'ZQ4': M.CONTEXT_WORDS['ZQ4'],
    'ZC12': M.CONTEXT_WORDS['ZC12'], 'ZK64': M.CONTEXT_WORDS['ZK64'],
    'L0': M.CONTEXT_WORDS['L0'], 'G': M.CONTEXT_WORDS['G'],
    FITTED: "the fitted model under one APL (E136's A1 at its fitted point, E171's base A1)",
    K0: "the family without its breadth weighting of APL->KC under one APL (E161's K0, E171's base K)",
    K0L0: "the family without its breadth weighting in L0's 529 uncoupled arbor units (K0's start and weights, E162's "
          "build at coupling 0)",
}
# the gains' bracket of the tied APL factor (E136's HOLD_RANGE_DIVISIVE_APL); every other read E139's (0.1, 10)
GAIN_APL_BRACKET: Tuple[float, float] = (0.01, 10.0)


def read_tag(context: str, arm: str, panel: str, wiring: str) -> str:
    """'<context>-<arm>_<panel>_<wiring>', e.g. 'ZQ4-D-cb_megamat_P3', 'K0L0-base_megamat_M2'."""
    if context not in ALL_CONTEXTS:
        raise ValueError(f'{context=}')
    parse_arm(arm)
    return f'{context}-{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(context, arm, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    context, arm = head.split('-', 1)
    if read_tag(context, arm, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return context, arm, panel, wiring


# ---------------------------------------------------------------------------
# the waves and the reads they list

WAVES: Dict[str, dict] = {
    'D': dict(words='the gain: D-c, D-b and D-cb in the eight contexts on T', budget=96),
    'M': dict(words='the curves: P2, P4, H and S at the three sites in the eight contexts on T', budget=384),
    'F': dict(words='the 15 arms at the fitted model under one APL on T', budget=60),
    'K': dict(words="P4-c, H-c and D-c without the breadth weighting, under one APL (K0) and in L0 (K0L0), with K0L0's "
                    "base", budget=28),
    'A': dict(words='P2-cb, P4-c, P4-cb, H-c, S-b and S-cb on the APL16 input under one APL on T', budget=24),
    'gated': dict(words='the gated reads (other wirings, place, coupled units, the fitted model inside compartments, a '
                        'release threshold, one number fitted, confirmation)', budget=257),
}
K_ARMS: Tuple[str, ...] = ('P4-c', 'H-c', 'D-c')
A_ARMS: Tuple[str, ...] = ('P2-cb', 'P4-c', 'P4-cb', 'H-c', 'S-b', 'S-cb')
# the order the entry drops reads in, if lanes run short (described; nothing is dropped by the code)
DROP_ORDER: Tuple[str, ...] = (
    "in the halves and the thirds, the arms other than P4-c, H-c, S-b and the three gains (72 reads)",
    'wave K (28)', "G's arms at the boutons alone (20)")
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'context', 'arm', 'map', 'site', 'panel', 'wiring', 'half',
                                 'option', 'listed', 'listed_host', 'listed_commit')


def _row(wave: str, context: str, arm: str, wiring: str, panel: str = PANEL) -> dict:
    m, s = parse_arm(arm)
    return dict(tag=read_tag(context, arm, panel, wiring), wave=wave, context=context, arm=arm, map=m, site=s,
                panel=panel, wiring=wiring, half='held', option=bool(arm != LINEAR and needs_option(arm)))


def planned_rows() -> List[dict]:
    """Every read the waves list (no gated read), in order: wave D (contexts in the entry's order, then the arms, then
    T's wirings), wave M likewise, wave F, wave K (K0L0's bases first, then K0's arms and K0L0's), wave A. 592 reads."""
    rows = []
    for ctx in CONTEXTS:
        rows += [_row('D', ctx, a, w) for a in GAIN_ARMS for w in T_WIRINGS]
    for ctx in CONTEXTS:
        rows += [_row('M', ctx, a, w) for a in CURVE_ARMS for w in T_WIRINGS]
    rows += [_row('F', FITTED, a, w) for a in ARMS for w in T_WIRINGS]
    rows += [_row('K', K0L0, LINEAR, w) for w in T_WIRINGS]
    for ctx in (K0, K0L0):
        rows += [_row('K', ctx, a, w) for a in K_ARMS for w in T_WIRINGS]
    rows += [_row('A', ONE, a, w, APL16) for a in A_ARMS for w in T_WIRINGS]
    return rows


def piece_a_rows() -> List[dict]:
    """The rows listed without olfsysm's option: wave D, and the gain arms (and K0L0's bases) of waves F and K."""
    return [r for r in planned_rows() if not r['option']]


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E191_apl_output_maps/ (created)."""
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


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _e92():
    from experiments import E92_gain as E92
    return E92


def _a2():
    return M._a2()


# ---------------------------------------------------------------------------
# olfsysm's curve option

def option_built() -> bool:
    """Whether the installed olfsysm has the curve option (piece O's build): its ModelParams carry
    `kc.apl_curve_claws` and the module `apl_curve` (bit-identical to the simulation's curve)."""
    try:
        import olfsysm
        mp = olfsysm.ModelParams()
        return hasattr(mp.kc, 'apl_curve_claws') and hasattr(olfsysm, 'apl_curve')
    except Exception:
        return False


def require_option() -> None:
    if not option_built():
        raise RuntimeError("this read needs olfsysm's curve option (mp.kc.apl_curve_*), which the installed build does "
                           "not have; atlas schedules the rebuild on each host with its lanes stopped")


def curve_params(arm: str, ref: float) -> Dict[str, object]:
    """The `apl_curve_*` parameters (pyolfsysm.mb_model's APL_CURVE_PARAMS) of a curve arm at a reference."""
    m, s = parse_arm(arm)
    if m not in CURVES:
        raise ValueError(f'{arm}: not a curve')
    c = CURVES[m]
    out: Dict[str, object] = {k: True for k in CURVE_SWITCHES[s]}
    out.update(apl_curve_ref=float(ref), apl_curve_n=float(c['n']), apl_curve_thr=float(c['thr']))
    if np.isfinite(c['ceiling']):
        out['apl_curve_ceiling'] = float(c['ceiling'])
    return out


def curve_values(map_: str, a) -> np.ndarray:
    """g(a) of a curve (pure; pyolfsysm's numpy port at reference 1): what a claw or bouton receives over the reference,
    at a potential a times the reference."""
    from pyolfsysm.mb_model import apl_curve
    c = CURVES[map_]
    return apl_curve(np.asarray(a, dtype=float), ref=1.0, n=c['n'], ceiling=c['ceiling'], thr=c['thr'])


def map_potentials(map_: str, A, ref: float) -> np.ndarray:
    """What a curve delivers for potentials `A` at the reference `ref` (pure; pyolfsysm's port): ref * g(A / ref);
    the potential itself (clipped at 0) for the gain and the base."""
    A = np.asarray(A, dtype=float)
    if map_ not in CURVES:
        return np.maximum(A, 0.0)
    from pyolfsysm.mb_model import apl_curve
    c = CURVES[map_]
    return apl_curve(A, ref=float(ref), n=c['n'], ceiling=c['ceiling'], thr=c['thr'])


# ---------------------------------------------------------------------------
# a context's base and reference

def base_run(context: str, wiring: str, panel: str = PANEL):
    """A context's base: its linear read with no gain on the wiring (E190's saved: the family's saved run under one
    APL, E187's saved L0 and G bases, else E190's base read there, a2's compartment bases; E171's starts for A1 and
    K0; E191's own K0L0 base read); None if absent."""
    E171, E187 = M._e171(), M._e187()
    kind = CONTEXT_KIND[context]
    if kind == 'one':
        try:
            return E171.start_of(CONTEXT_START[context], wiring, panel)[1]
        except (FileNotFoundError, ValueError):
            return None
    if panel != PANEL:
        return None
    if context in ('L0', 'G'):
        r = E187.saved_base_run(context, wiring)
        return r if r is not None else M.load_run(M.read_tag(context, 'base', PANEL, wiring))
    if kind == 'zone':
        return M.load_run(M.read_tag(context, 'base', PANEL, wiring))
    if context == K0L0:
        return load_run(read_tag(K0L0, LINEAR, PANEL, wiring))
    raise ValueError(f'{context=}')


def base_potentials(context: str, wiring: str) -> Optional[pd.DataFrame]:
    """A local context's base's units' potentials (rows condition, window, odor; columns the units), as saved; None
    under one APL or if absent."""
    if CONTEXT_KIND[context] == 'one':
        return None
    if context in ('L0', 'G'):
        p = M._e187().saved_potentials(context, wiring)
        if p is not None:
            return p
        tag, dirs = M.read_tag(context, 'base', PANEL, wiring), M.read_dirs()
    elif context == K0L0:
        tag, dirs = read_tag(K0L0, LINEAR, PANEL, wiring), read_dirs()
    else:
        tag, dirs = M.read_tag(context, 'base', PANEL, wiring), M.read_dirs()
    fresh(*dirs)
    for d in dirs:
        q = Path(d) / f'{tag}_unit_potentials.parquet'
        if q.exists():
            return pd.read_parquet(q)
    return None


def reference_of(apl: pd.DataFrame, odors: Optional[Sequence[str]] = None) -> float:
    """The reference (pure): the mean over `odors` (all where None) of APL's response-window means with APL on (a
    saved run's 'apl' table, odor x window; with units their mean over units, olfsysm's inh_sims)."""
    a = apl['win']
    if odors is not None:
        a = a.reindex([str(o) for o in odors])
        if a.isna().any():
            raise ValueError(f'odors missing from the APL table: {list(a.index[a.isna()])}')
    v = float(a.to_numpy(dtype=float).mean())
    if not (np.isfinite(v) and v > 0):
        raise ValueError(f'a reference must be finite and > 0, not {v}')
    return v


def reference(context: str, wiring: str, panel: str = PANEL) -> float:
    """A context's reference on a wiring (the entry's: the mean of the base's potentials over units, megamat's odors and
    the response window, from the base's saved run, APL on; OPEN_POINTS 'reference'): on megamat every odor of the
    base's run; on the APL16 input megamat's twelve odors of the family's APL16 run."""
    run = base_run(context, wiring, panel)
    if run is None:
        raise FileNotFoundError(f"{context}'s base on {wiring} ({panel}) is not saved")
    return reference_of(run.conditions['on']['apl'], None if panel == PANEL else H.MEGAMAT12)


# ---------------------------------------------------------------------------
# a read: the model in its context, the map set, the hold and the run

def hold(built, params: Mapping[str, float], targets: Tuple[int, int], size: int, label: str, gain: bool) -> dict:
    """E161's `hold_arm` (E139's form); for a gain, E139's form with E136's wider bracket of the tied APL factor
    (`GAIN_APL_BRACKET`)."""
    E161 = M._e161()
    if not gain:
        return E161.hold_arm(built, params, targets, size, label=label)
    from experiments.E69_kc_firing_ceiling import BISECT_ITERS
    from pyolfsysm import tuning
    hf = E161.HOLD_FORMS[E161.HOLD_FORM]
    return tuning.hold_rates(built.sim, dict(params), target_off=int(targets[0]), target_on=int(targets[1]),
                             size=int(size), off_params=dict(E161.APL_OFF), tied_on=hf['tied_on'],
                             thr_bracket=hf['thr_bracket'], thr_step=hf['thr_step'], apl_bracket=GAIN_APL_BRACKET,
                             apl_step=hf['apl_step'], label=label, max_iters=BISECT_ITERS)


def apply_arm(built, arm: str, ref: Optional[float] = None) -> dict:
    """Sets an arm's map on a built model's olfsysm parameters, before any of its simulations: a gain by E92's
    `set_form`, a curve by pyolfsysm's `set_apl_curve_params` at `ref` (refused without the option's build); the base
    sets nothing (and checks the model is linear). Returns the record."""
    mp, _, _ = built.vars()
    if arm == LINEAR:
        if bool(mp.kc.apl_inh_divisive) or bool(mp.pn.bouton_inh_divisive) or \
                bool(getattr(mp.kc, 'apl_curve_claws', False)) or bool(getattr(mp.kc, 'apl_curve_boutons', False)):
            raise RuntimeError('a base read on a model that is not linear')
        return dict(arm=LINEAR)
    m, s = parse_arm(arm)
    if m == GAIN:
        _e92().set_form(mp, GAIN_FORM[s])
        return dict(arm=arm, form=GAIN_FORM[s], apl_inh_divisive=bool(mp.kc.apl_inh_divisive),
                    bouton_inh_divisive=bool(mp.pn.bouton_inh_divisive))
    require_option()
    if ref is None:
        raise ValueError(f'{arm}: a curve needs its reference')
    from pyolfsysm.mb_model import set_apl_curve_params
    p = curve_params(arm, ref)
    set_apl_curve_params(mp, p)
    return dict(arm=arm, **p)


class _GReaderFactory:
    cls = None


def g_reader(inner):
    """G's claw reader following the run's form: E185's `ChannelClawReader` (the units' drive factored and checked)
    whose claws are read with kcq.apl_units' form-aware `claw_inputs_units` (divisive where the run's claws are)."""
    E185 = M._e185()
    if _GReaderFactory.cls is None:
        class GChannelReader(E185.ChannelClawReader):
            def for_run(self, mp, rv, windows):
                from pyolfsysm.mb_model import get_sim_var
                from scipy import sparse
                step = self.step(mp, rv)
                btn = get_sim_var(rv.pn, 'bouton_sims')
                inh_all = get_sim_var(rv.kc, 'inh_sims')
                apl_kc = sparse.csr_matrix(rv.kc.wAPLKC_units)
                rec = dict(windows=list(windows), potentials={})
                AU.RECORDS.append(rec)
                cur: dict = {}

                def odor_reader(i: int, odor: str, window: str):
                    if cur.get('i') != i:
                        u = AU.unit_potentials(mp, rv, np.asarray(btn[i]), inh_mean=np.asarray(inh_all[i]).ravel(),
                                               tol=E185.MEAN_CHECK_TOL, step=step)
                        cur.clear()
                        cur.update(i=i, u=u)
                        rec['potentials'][odor] = {x: u[:, idx].mean(axis=1) for x, idx in windows.items()}
                    u, idx = cur['u'], windows[window]

                    def reader(Wm, b, inh, wk):
                        return AU.claw_inputs_units(Wm, b, u[:, idx - 1], wk, apl_kc, divisive=step.kc_div)
                    return reader
                return odor_reader
        _GReaderFactory.cls = GChannelReader
    return _GReaderFactory.cls(inner.mix, inner.claw_unit, inner.bouton_unit, inner.seed)


def one_apl_reader(arm: str):
    """The claw reader of a read under one APL: E90's subtractive one (None) unless the claws' inhibition is divided
    (E136's `claw_inputs_divisive`); a curve at the claws is piece B's."""
    if arm == LINEAR:
        return None
    m, s = parse_arm(arm)
    if m == GAIN:
        return M._e136().claw_inputs_divisive if 'c' in s else None
    raise NotImplementedError(f'{arm}: the curve readers are piece B')


def build_panel(base: str, wiring: str, panel: str, params: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """E184's `hold_and_run_panel`'s build: a base's model on a panel's input with its four unscaled APL weights set
    in place (E183's `build_with` on megamat)."""
    from experiments import E134_population_baseline as B
    E171, E183 = M._e171(), M._e183()
    if panel == PANEL:
        return E183.build_with(base, wiring, dict(params), weights)
    built = B.build_family(wiring, panel, dict(params), extra_kws=E171.base_kws(base, wiring, panel))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    shas = {}
    for name in E183.CELLS:
        w = weights[name]
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
        shas[name] = E183._sha(w.to_numpy())
    built.info.update(base=base, e183_weights_sha256=shas)
    return built


def build_context(context: str, wiring: str, panel: str, params: Mapping[str, float],
                  weights: Mapping[str, pd.Series], W: pd.DataFrame, lock190: Optional[Mapping] = None):
    """The model of a read in its context, before its map: under one APL E183's `build_with` (E184's panel build on
    another panel); L0 and K0L0 E187's `build_context('L0', ...)` (E162's build at coupling 0, the weights set in
    place); G E187's `build_context('G', ...)` after its `context_check`; a compartment context E183's `build_with` and
    a2's merged tables (E185's `set_units`, zero coupling). Returns (built, G's E185 reader or None, build record or
    None)."""
    E183, E185, E187 = M._e183(), M._e185(), M._e187()
    kind = CONTEXT_KIND[context]
    if kind == 'one':
        return build_panel(CONTEXT_START[context], wiring, panel, params, weights), None, None
    if panel != PANEL:
        raise ValueError(f'{context}: megamat only (a panel path in a local context is written only if a gate opens it)')
    if kind == 'units':
        built, _, rec = E187.build_context('L0', wiring, params, weights, W)
        return built, None, rec
    if kind == 'channels':
        lk185 = E187.context_check('G', E187.require_lock(check_git=False))
        built, reader, rec = E187.build_context('G', wiring, params, weights, W, lk185)
        return built, reader, rec
    lock190 = lock190 if lock190 is not None else M.require_lock(check_git=False)
    built = E183.build_with('F', wiring, dict(params), weights)
    rec = E185.set_units(built, _a2().context_tables(context, lock190))
    rec.update(context=context, partition_sha256=_a2().context_record(context, lock190)['sha256'])
    return built, None, rec


def hold_and_run_arm(context: str, wiring: str, panel: str, arm: str, weights: Mapping[str, pd.Series],
                     W: pd.DataFrame, label: str, ref: Optional[float] = None, lock190: Optional[Mapping] = None
                     ) -> dict:
    """A read: the context's model (`build_context`) from its start's parameters (E171's `start_of`), its map set
    (`apply_arm`), both response counts of the start run held (`hold`), in a local context E162's APL-off check,
    both conditions run with every stage saved and the claws read as olfsysm forms them, which must give the hold's
    outputs exactly; in a local context the units' potentials beside (E162's or E185's `potentials_table`). Returns
    E190's dict (out, hold, params, params_off, targets, read_targets, built, start_run, start_params, thresholds,
    build, apl_off, potentials, seconds, peak_rss_gb) with 'form' (the map's record)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E162, E171 = M._e161(), M._e162(), M._e171()
    t0 = time.time()
    with M._family_module() as F:
        rlock = R.require_lock()
        p0, start = E171.start_of(CONTEXT_START[context], wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, inner, build = build_context(context, wiring, panel, p0, weights, W, lock190)
    form = apply_arm(built, arm, ref)
    kind = CONTEXT_KIND[context]
    reader = (one_apl_reader(arm) if kind == 'one' else g_reader(inner) if kind == 'channels'
              else AU.UnitsClawReader())
    hd = hold(built, p0, targets[:2], size, label, arm != LINEAR and is_gain(arm))
    if int(hd['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hd['on'][0].size} entries, the saved run {size}")
    off = E162.apl_off_check(hd, start) if kind != 'one' else None
    p, poff = dict(hd['params']), dict(hd['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hd[c][1]) or B._differ(out[c]['responses'], hd[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    pot = None
    if kind == 'channels':
        pot = M._e185().potentials_table(list(AU.RECORDS), build['units'])
        build['factored_checks'] = reader.checks
    elif kind != 'one':
        pot = E162.potentials_table(list(AU.RECORDS), int(build['n_units']))
    AU.RECORDS.clear()
    _, rv, _ = built.vars()
    return dict(out=out, hold=hd, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=build,
                apl_off=off, potentials=pot, form=form, seconds=round(time.time() - t0, 1),
                peak_rss_gb=M._e187()._peak_rss_gb())


def run_read(row: Mapping, lock190: Optional[Mapping] = None) -> dict:
    """One listed read without claiming or saving: the context's base weights (E183's `base_weights` of its start; no
    gain by glomerulus or by compartment) through `hold_and_run_arm` (a curve at its context's reference); adds
    'weights', 'base_weights', 'W', 'factor_record' and 'reference'."""
    E183 = M._e183()
    context, arm, wiring, panel = str(row['context']), str(row['arm']), str(row['wiring']), str(row['panel'])
    bw, W = E183.base_weights(CONTEXT_START[context], wiring)
    w = {c: bw[c] for c in E183.CELLS}
    ref = reference(context, wiring, panel) if arm != LINEAR and needs_option(arm) else None
    rr = hold_and_run_arm(context, wiring, panel, arm, w, W, f"E191 {row['tag']}", ref=ref, lock190=lock190)
    rr.update(weights=w, base_weights=bw, W=W, factor_record=dict(parts=[], cells=[]), reference=ref)
    return rr


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

READ_LIST = 'read_list.csv'


def read_list() -> pd.DataFrame:
    """read_list.csv (the folder made `fresh` first), every column as text but 'order'."""
    fresh(out_dir())
    p = out_dir() / READ_LIST
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def append_reads(rows: Sequence[dict], cap: int = READ_CAP, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to the read list after the last (a tag already listed is kept as it is), refusing past the cap or a
    wave's budget. Returns the list."""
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
        r.update(order=start + i, option=str(bool(r['option'])), **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    if len(df) > int(cap) or over:
        raise RuntimeError(f"the read list would pass the cap ({len(df)} of {cap}) or a wave's budget ({over})")
    tmp = out_dir() / f'.{READ_LIST}.{_host()}.{os.getpid()}.tmp'
    df.to_csv(tmp, index=False)
    os.replace(tmp, out_dir() / READ_LIST)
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


def e190_open() -> int:
    """The number of E190's listed reads open to its lanes now: neither done nor claimed, without the reads its lanes
    may not take yet (L1's while its identity is not exact, a2's while a2 is not open: E190's `part_read`'s rules). A
    lane takes E191's rows only when this is 0."""
    rl = M.read_list()
    if not len(rl):
        return 0
    lock190 = M.require_lock(check_git=False)
    done = set(M.reads_table()['tag'].astype(str))
    cdir = M.out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    if M.identity_state(lock190, (M.L1_IDENTITY,)) != 'exact':
        rl = rl[~rl['context'].isin(tuple(M.COUPLED))]
    if (rl['wave'] == M.A2_WAVE).any() and not M.a2_open(lock190):
        rl = rl[rl['wave'] != M.A2_WAVE]
    return int(sum(1 for t in rl['tag'].astype(str) if t not in done and t not in claims))


def e190_contexts() -> Dict[str, dict]:
    """What E190's a2 says of each compartment context read here (no simulation): whether its base was held on every
    wiring of T (E190's reads table: no hold at a bound), and whether it moves megamat with no gain (a2's
    score_a2_contexts.csv, once written; None before). A context whose base was not held is not read; one that moves
    megamat is read first."""
    rt = M.reads_table()
    by_tag = rt.set_index('tag') if len(rt) else pd.DataFrame()
    sc_path = M.out_dir() / 'score_a2_contexts.csv'
    sc = pd.read_csv(sc_path) if sc_path.exists() else None
    out = {}
    for ctx in Z_READ:
        held = True
        for w in T_WIRINGS:
            t = M.read_tag(ctx, 'base', PANEL, w)
            if t not in by_tag.index:
                held = None if held is not False else held
                continue
            r = by_tag.loc[t]
            if str(r.get('at_bound_thr')).lower() == 'true' or str(r.get('at_bound_apl')).lower() == 'true':
                held = False
        moves = None
        if sc is not None and ctx in set(sc['context'].astype(str)):
            v = sc[sc['context'].astype(str) == ctx]['moves_megamat'].iloc[0]
            moves = None if pd.isna(v) else str(v).lower() == 'true'
        out[ctx] = dict(held=held, moves=moves)
    return out


def lane_order(rows: Sequence[Mapping], contexts: Mapping[str, Mapping]) -> List[Mapping]:
    """The rows a lane takes, in its order (pure): rows in a context whose base was not held left out; rows in a
    context that moves megamat with no gain first; otherwise the list's order."""
    keep = [r for r in rows if (contexts.get(str(r['context'])) or {}).get('held') is not False]
    first = [r for r in keep if (contexts.get(str(r['context'])) or {}).get('moves')]
    return first + [r for r in keep if r not in first]


def row_ready(row: Mapping, lock: Mapping, option: Optional[bool] = None, done: Optional[set] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: part I's identities of the lock exact (outcome (z) stops
    everything); a read in L0, K0L0 or a compartment the units' claws check (`clawsD`) exact; a read that needs the
    olfsysm option the option's build installed and the option's identities exact; a curve in K0L0 K0L0's base on the
    wiring read; the identities of record it stands on (E190's part I for G, E171's for A1, E183's K for K0 and
    K0L0)."""
    if identity_state(lock) != 'exact':
        return False, f'part I is {identity_state(lock)}'
    ctx, arm = str(row['context']), str(row['arm'])
    if CONTEXT_KIND[ctx] in ('units', 'zone') and identity_state(lock, (CLAWS_CHECK,)) != 'exact':
        return False, 'the units\' claws check (clawsD) is not exact'
    if arm != LINEAR and needs_option(arm):
        if not (option_built() if option is None else option):
            return False, "olfsysm's curve option is not built here"
        if identity_state(lock, OPTION_IDENTITIES) != 'exact':
            return False, "the option's identities are not exact"
        if ctx == K0L0 and read_tag(K0L0, LINEAR, PANEL, str(row['wiring'])) not in (done or set()):
            return False, "K0L0's base on the wiring is not read"
    for k, st in identities_of_record(row).items():
        if st != 'exact':
            return False, f'{k} is {st}'
    return True, ''


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I: E190's part I for G (its path), E190's for A1 and K0
    (E171's of A1, E183's of K; E190's `identities_of_record`), E183's of K for K0L0."""
    ctx = str(row['context'])
    if ctx == 'G':
        return {'E190 part I': M.identity_state(M.require_lock(check_git=False))}
    if ctx in (FITTED, K0):
        return M.identities_of_record(dict(context=ctx, panel=str(row['panel'])))
    if ctx == K0L0:
        return M.identities_of_record(dict(context=K0, panel=PANEL))
    return {}


ROW_META: Tuple[str, ...] = ('wave', 'context', 'arm', 'map', 'site', 'panel', 'wiring', 'half')


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet, <tag>_boutons.parquet and
    (local contexts) <tag>_unit_potentials.parquet beside, its row in reads_<host>_<lane>.csv and its provenance in
    provenance_read_<host>_<lane>.json (E190's `save_read` with E191's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183, F = M._e161(), M._e183(), M._e136()
    tag = str(row['tag'])
    wiring, panel = str(row['wiring']), str(row['panel'])
    out, hd, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    build = rr.get('build') or {}
    info = _js(dict(model='C2', reading='read', experiment=EXPERIMENT, tag=tag, **meta,
                    start=CONTEXT_START[str(row['context'])], params=p, params_off=poff,
                    start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                    apl_bracket=list(GAIN_APL_BRACKET) if str(row['map']) == GAIN else
                    list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket']),
                    form=rr.get('form'), reference=rr.get('reference'),
                    apl_unit_build={k: v for k, v in build.items() if k not in ('units', 'factored_checks')}
                    if build else None, apl_off=rr.get('apl_off'),
                    hold={k: v for k, v in hd.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        M._put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        M._put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
        if rr.get('potentials') is not None:
            M._put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    if rr.get('potentials') is not None:
        M._put_parquet(rr['potentials'], out_dir() / 'unit_potentials' / f'{tag}.parquet')
    rec = dict(tag=tag, **meta, start=CONTEXT_START[str(row['context'])], hold_form=E161.HOLD_FORM,
               n_units=int(build.get('n_units', 1)) if build else 1, reference=rr.get('reference'),
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = E183.read_coresponse(rr, tag, wiring) if panel == PANEL else {}
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hd['thr_factor'], apl_factor=hd['apl_factor'], at_bound_thr=hd['at_bound_thr'],
               at_bound_apl=hd['at_bound_apl'], hold_n_sims=hd['n_sims'],
               apl_off_spike_counts_differ=(rr.get('apl_off') or {}).get('apl_off_spike_counts_differ'),
               apl_off_responses_differ=(rr.get('apl_off') or {}).get('apl_off_responses_differ'),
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
    """RuntimeError unless every listed read is one of the lock's planned reads, with the lock's wave, context, arm,
    panel and wiring (the gated reads are checked by their gate's rule, piece B)."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    for r in rl.to_dict('records'):
        if r['wave'] == 'gated':
            raise RuntimeError(f"{r['tag']}: a gated read before piece B's rules")
        f = fixed.get(r['tag'])
        if f is None or any(str(f[k]) != str(r[k]) for k in ('wave', 'context', 'arm', 'panel', 'wiring')):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None,
         lock190: Optional[Mapping] = None) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed
    elsewhere; released on failure), refused unless it is ready (`row_ready`)."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock, done=done)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E191 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row, lock190)
        out = save_read(row, rr, lane, lock)
        print(f"E191 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, rate on {out['rate_on']:.4f} / off "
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
              wait_e190_min: Optional[float] = None, log=print) -> int:
    """A lane of the read list in its order (`lane_order`; reversed with `reverse`; only `waves` where given), by
    claims, skipping what is done, claimed elsewhere or not ready (`row_ready`), under the committed lock and an exact
    part I (a failed one stops the lane: outcome (z)). Before each read E190's lanes come first: while E190 lists reads
    open to them (`e190_open`) the lane waits `wait_e190_min` minutes at a time, or, without it, exits with
    EXIT_WAIT_E190. The list is read again when the lane reaches its end; the lane ends when none is left to it. After a
    read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E191's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f'E191 lane {lane}: part I is not recorded exact under this lock; no read runs yet')
        return 0
    lock190 = M.require_lock(check_git=False)
    n, tried = 0, set()
    opt = option_built()
    while True:
        rl = read_list().sort_values('order')
        if waves:
            rl = rl[rl['wave'].isin(waves)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        rows = lane_order(rows, e190_contexts())
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock, opt, done)[0]]
        if not todo:
            held = len(rows) - len(todo)
            if held:
                log(f'E191 lane {lane}: {held} listed reads not ready here ({row_ready(rows[0], lock, opt, done)[1]})')
            break
        k = e190_open()
        if k:
            if not wait_e190_min:
                log(f'E191 lane {lane}: E190 lists {k} reads open; E191 waits (exit {EXIT_WAIT_E190}), {_now()}')
                sys.exit(EXIT_WAIT_E190)
            log(f'E191 lane {lane}: E190 lists {k} reads open; waiting {wait_e190_min:g} min')
            time.sleep(60 * float(wait_e190_min))
            continue
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, reclaim, set(reads_table()['tag'].astype(str)), lock190)
        if out is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E191 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E191 lane {lane}: {n} reads made, {_now()}')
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
        log(rl.groupby(['wave', 'context', 'state']).size().to_string())
        log(f'{len(rl)} reads listed of the cap {READ_CAP}; E190 lists {e190_open()} open')
    else:
        log('E191: no reads listed')
    return rl


def part_plan(log=print) -> pd.DataFrame:
    """Lists piece A's reads (no simulation): wave D, and the gain arms and K0L0's bases of waves F and K (120), the
    lock's, in its order; a compartment context whose base E190 could not hold is not listed."""
    lock = require_lock()
    ctxs = e190_contexts()
    rows = [r for r in piece_a_rows() if (ctxs.get(r['context']) or {}).get('held') is not False]
    dropped = sorted({r['context'] for r in piece_a_rows()} - {r['context'] for r in rows})
    rl = append_reads(rows)
    check_listed(rl, lock)
    log(f'E191 plan: {len(rl)} reads listed ({rl.groupby("wave").size().to_dict()}); contexts not read (base not held '
        f'in a2): {dropped or "none"}')
    return rl


# ---------------------------------------------------------------------------
# part I

LOCK_IDENTITIES: Tuple[str, ...] = ('zero', 'L0', 'ZQ4', 'E136')
CLAWS_CHECK = 'clawsD'
OPTION_IDENTITIES: Tuple[str, ...] = ('linF', 'linL0', 'linZQ4', 'curveL0')
E136_POINT_TAG = f'A2_{PANEL}_{IDENTITY_WIRING}'
CLAWS_ARM = 'D-cb'
CLAWS_ODORS: Tuple[str, ...] = ('eb', '1-8ol')


def identity_zero() -> dict:
    """'zero': the path with every map off under one APL on P3 against the family's saved megamat run (E189's
    `identity_b_record`: 0 differing counts and responses, both factors exactly 1)."""
    rr = run_read(dict(_row('I', ONE, LINEAR, IDENTITY_WIRING), tag='E191 identity zero'))
    rec = dict(M._e189().identity_b_record(rr, True), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    gc.collect()
    return rec


def _saved_potentials_of(tag: str, dirs: Sequence[Path]) -> Optional[pd.DataFrame]:
    fresh(*dirs)
    for d in dirs:
        q = Path(d) / f'{tag}_unit_potentials.parquet'
        if q.exists():
            return pd.read_parquet(q)
    return None


def identity_local(context: str) -> dict:
    """'L0' or 'ZQ4': the path with every map off in the context on P3 against its saved base (E162's U0, E190's
    ZQ4-base; E187's `identity_record`: 0 differing counts and responses, the held parameters the saved read's)."""
    E187 = M._e187()
    if context == 'L0':
        saved, pot = E187.saved_base_run('L0', IDENTITY_WIRING), E187.saved_potentials('L0', IDENTITY_WIRING)
    else:
        tag = M.read_tag(context, 'base', PANEL, IDENTITY_WIRING)
        saved, pot = M.load_run(tag), _saved_potentials_of(tag, M.read_dirs())
    if saved is None:
        raise FileNotFoundError(f'{context}: no saved base read on {IDENTITY_WIRING}')
    rr = run_read(dict(_row('I', context, LINEAR, IDENTITY_WIRING), tag=f'E191 identity {context}'))
    rec = dict(E187.identity_record(rr, saved, context, pot), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    gc.collect()
    return rec


def e136_point() -> dict:
    """E136's saved read of the gain at the claws on P3 (its arm A2 at its fitted point, z 0): the run, its params and
    the sha256 of its run.json."""
    from kcq import stage_readings as R
    with M._family_module() as F:
        dirs = F.read_dirs()
        fresh(*dirs)
        run = R.load_step3_run(E136_POINT_TAG, dirs=dirs)
    j = next((Path(d) / f'{E136_POINT_TAG}_run.json' for d in dirs if (Path(d) / f'{E136_POINT_TAG}_run.json').exists()),
             None)
    info = run.info or {}
    return dict(run=run, params=dict(info['params']), params_off=dict(info['params_off']), z=info.get('z'),
                arm=info.get('arm'), file=str(j), sha256=_sha256_file(j) if j else None)


def identity_e136() -> dict:
    """'E136': the gain at the claws (D-c, set on the built family as E92 set it) under one APL on P3, run at E136's
    saved A2 point's parameters (no hold), against E136's saved read: 0 differing counts and responses with APL on and
    off; the claws' window means beside (E136's divisive reader on both)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E183 = M._e161(), M._e183()
    t0 = time.time()
    pt = e136_point()
    if pt['arm'] != 'A2' or any(float(v) != 0.0 for v in (pt['z'] or {}).values()):
        raise RuntimeError(f"E136's saved point is not A2 at z 0: {pt['arm']} {pt['z']}")
    bw, W = E183.base_weights('F', IDENTITY_WIRING)
    built = E183.build_with('F', IDENTITY_WIRING, pt['params'], bw)
    form = apply_arm(built, 'D-c')
    out = B.run_stages(B.Point(PANEL, 'held', IDENTITY_WIRING), built, pt['params'], pt['params_off'],
                       claw_reader=one_apl_reader('D-c'))
    saved = pt['run']
    rec = dict(against=saved.tag, against_file=pt['file'], against_sha256=pt['sha256'], form=form,
               differ={f'{c}_{k}': E161._differ(out[c][k], saved.conditions[c][k])
                       for c in R.CONDITIONS for k in ('spike_counts', 'responses')})
    try:
        a, b = out['on']['claw_win'], saved.conditions['on']['claw_win']
        rec['claw_win_max_abs_diff'] = float(np.max(np.abs(a.reindex(index=b.index, columns=b.columns)
                                                           .to_numpy(dtype=float) - b.to_numpy(dtype=float))))
    except Exception as e:      # beside, a description
        rec['claw_win_max_abs_diff'] = f'{type(e).__name__}: {e}'[:200]
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    rec['seconds'] = round(time.time() - t0, 1)
    del built, out
    gc.collect()
    return rec


def claws_check(arm: str = CLAWS_ARM, wiring: str = IDENTITY_WIRING, odors: Sequence[str] = CLAWS_ODORS,
                ref: Optional[float] = None) -> dict:
    """'clawsD' (and piece B's 'curveL0'): the units' reading under an arm's map against olfsysm's own, on two odors
    (E162's `claw_identity` with the map set before the run): the family with the hemibrain's 529 units at coupling 0
    on the megamat input restricted to `odors`, built with olfsysm's dynamics recorded, APL on at the wiring's held
    megamat point; the units' potentials integrated again against olfsysm's apl_unit_inh_sims and the claws read with
    each claw's own inhibition against olfsysm's claw_sims, at every step after the first. 'exact' when every claw value
    is equal and the potentials agree to 1e-9 of their largest."""
    from pyolfsysm.mb_model import get_sim_var
    from experiments import E10_joint_fit as J
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    E162 = M._e162()
    t0 = time.time()
    Pp = E83.wiring_parts(wiring)
    orn = B.panel_input(PANEL)
    cols = [c for c in orn.columns if H.odor_abbrev(c) in odors]
    with M._family_module() as F:
        p, _ = F.start_params(wiring)
    wnorm, W = Pp['wnorm'], Pp['W']
    wAPLKC = J.breadth_weights(wnorm['wAPLKC'], Pp['breadth'], E83.BREADTH_K)
    kws = dict(J.base_kws(None), **E162.units_kws(0.0), kc_kc_inh=p['wKCKC_scale'], kc_kc_tau=J.TAU,
               return_dynamics=True, delete_pretime=False)
    sim, cells, _ = AU.units_simulator(orn[cols], p, kws, W, dict(wAPLKC=wAPLKC, wKCAPL=wnorm['wKCAPL'],
                                                                   wAPLPN=wnorm['wAPLPN'], wPNAPL=wnorm['wPNAPL']))
    mp, rv = cells['mp'].cell_contents, cells['rv'].cell_contents
    form = apply_arm(SimpleNamespace(vars=lambda: (mp, rv, None)), arm, ref)
    sim(dict(p))
    btn = get_sim_var(rv.pn, 'bouton_sims')
    inh = get_sim_var(rv.kc, 'inh_sims')
    claws = get_sim_var(rv.kc, 'claw_sims')
    units = get_sim_var(rv.kc, 'apl_unit_inh_sims')
    step = AU._UnitStep(mp, rv)
    Wm = W.to_numpy(dtype=float)
    wk = np.asarray(rv.kc.wAPLKC, dtype=float).ravel()
    res = dict(arm=arm, form=form, wiring=wiring, odors=[H.odor_abbrev(c) for c in cols], n_units=step.n,
               potentials_max_abs_diff=0.0, potentials_max_abs=0.0, claw_values_differ=0, claw_max_abs_diff=0.0,
               claw_max_abs=0.0, steps_compared=0)
    for i in range(len(cols)):
        b = np.asarray(btn[i])
        u = AU.unit_potentials(mp, rv, b, inh_mean=np.asarray(inh[i]).ravel(), step=step)
        o = np.asarray(units[i])
        if o.shape != u.shape:
            raise RuntimeError(f"olfsysm's unit potentials {o.shape}, integrated again {u.shape}")
        res['potentials_max_abs_diff'] = max(res['potentials_max_abs_diff'], float(np.max(np.abs(u - o))))
        res['potentials_max_abs'] = max(res['potentials_max_abs'], float(np.max(np.abs(o))))
        ok = np.flatnonzero(~np.isnan(b).any(axis=0))
        ok = ok[ok >= 1]
        x = AU.claw_inputs_units(Wm, b[:, ok], u[:, ok - 1], wk, rv.kc.wAPLKC_units, divisive=step.kc_div)
        c = np.asarray(claws[i])[:, ok]
        res['claw_values_differ'] += int((x != c).sum())
        res['claw_max_abs_diff'] = max(res['claw_max_abs_diff'], float(np.max(np.abs(x - c))))
        res['claw_max_abs'] = max(res['claw_max_abs'], float(np.max(np.abs(c))))
        res['steps_compared'] += int(len(ok))
    res['exact'] = bool(res['steps_compared'] > 0 and res['claw_max_abs_diff'] <= 1e-9 * max(res['claw_max_abs'], 1e-300)
                        and res['potentials_max_abs_diff'] <= 1e-9 * max(res['potentials_max_abs'], 1e-300))
    res['seconds'] = round(time.time() - t0, 1)
    del sim, cells, rv, btn, claws, units
    gc.collect()
    return res


IDENTITY_FUNCS = {
    'zero': identity_zero, 'L0': lambda: identity_local('L0'), 'ZQ4': lambda: identity_local('ZQ4'),
    'E136': identity_e136, CLAWS_CHECK: lambda: claws_check(CLAWS_ARM),
}


def _lock_chain(lock: Mapping) -> set:
    return {x for x in (lock.get('sha256'), lock.get('results_sha256')) if x}


def part_identity(which: Sequence[str] = LOCK_IDENTITIES + (CLAWS_CHECK,), write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends, merged with the others' records made
    under the same lock."""
    lock = require_lock()
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    for k in which:
        if k not in IDENTITY_FUNCS:
            raise NotImplementedError(f"identity {k}: the option's identities are piece B's")
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(IDENTITY_FUNCS[k]())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E191 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in LOCK_IDENTITIES + (CLAWS_CHECK,) + OPTION_IDENTITIES
                        if x in rec}
        if write:
            _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = LOCK_IDENTITIES) -> str:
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
# the lock

DEFINITIONS: Dict[str, str] = {
    'base': ("E190's: the unrefitted family (E183's F) on its eight wirings, S (real, P1, P2, M1) and T (P3, P4, M2, "
             "M3); half a the fit half and half b the held-out half; megamat's stage error on strength by odor; T "
             "against half b of record, T against half a beside"),
    'contexts': ("one APL (F); ZH2, ZR3, ZQ4, ZC12 and ZK64 (a2's partitions, by their sha256 in E190's lock); L0 and G "
                 "(E187's); at the fitted model under one APL (A1); without the breadth weighting under one APL (K0) "
                 "and in L0 (K0L0). Every gain by glomerulus or by compartment is at score 0. ZH1 and L1 enter only "
                 "through a gate"),
    'context_base': "a context's linear read with no gain on the same wiring: E190's, saved (K0L0's read in wave K)",
    'hold': ("E139's on every read (E161's hold_arm), at the start run's own two response counts; the gains with E136's "
             "wider range for the tied factor (0.01 to 10); a hold that ends at a bound gives no class"),
    'arm': "a map at a site in a context; its change is from its context's base",
    'maps': ("P2, P4: the reference times a^n, n 2 and 4; H: the reference times a^4 / (0.5 + 0.5 a^4); S: the "
             "reference times a / (0.5 + 0.5 a); D: the drive divided by 1 plus the linear inhibition. a is a unit's "
             "potential at the step before over the context's reference; each curve returns the reference at a = 1"),
    'sites': "at the claws (c), at the boutons (b), at both (cb): five maps at three sites are 15 arms a context",
    'per_compartment': ("a curve has the same numbers everywhere and acts on each unit's own potential, before the "
                        "share-weighted sum; under one APL the unit is the whole arbor"),
    'reference': ("the mean of the context's base potentials over units, megamat's odors and the response window, on "
                  "the same wiring, from the base's saved run"),
    'folds': "E184's four", 'permutations': "E136's 20 of the odor labels of half a (seed 136)",
    'budget': "860 reads at most; anything the entry leaves open is written here as an open point with the choice made",
    'e190_first': "a lane takes this entry's rows only when E190 lists none open",
}
CLASSES: Dict[str, str] = {
    'does_nothing': "megamat's stage error within 0.020 of the base's on T against both halves",
    'moves_megamat': ("beyond 0.020 and twice its standard error over T's wirings, against half b and likewise against "
                      "half a; it 'falls' toward the flies or 'rises' away"),
    'at_a_stages_cost': ("it falls, and one megamat stage's error on strength rises by more than its bar (0.015, 0.017, "
                         "0.057)"),
    'holds_on_odors_left_out': ("for each fold, the arm that lowers the error most on the other folds' odors' entries is "
                                "chosen on T against half a, linear APL if none does; its fall is read on the left-out "
                                "fold's entries against half b; the falls pooled over the folds must be at least half "
                                "of what the arm chosen on all odors gives on the same entries"),
    'beyond_the_chance_of_the_grid': ("the same choice against each of the 20 odor-permuted versions of half a; the fall "
                                      "chosen against the recorded flies must exceed the fall chosen against at least "
                                      "19 of them, each on its own flies"),
    'passes_the_guard': ("E139's class on the eight wirings is 'improves', against the family and, beside, against the "
                         "context's base"),
    'below_the_family': "a1's class, for an arm in a local context",
    'a_compartment_changes_what_the_map_does': ("E187's class with the map in the gain's place: the arm's change in the "
                                                "context differs from the same arm's change under one APL by more than "
                                                "0.020 and twice the standard error of the per-wiring differences, "
                                                "against both halves"),
    'specific_to_place': ("the arm falls further than in all three random partitions, by more than the bar; 'a gain "
                          "by place': the frozen curve keeps at least half of the arm's change"),
    'holds_with_coupled_units': "in L1 the arm keeps at least half of its change in L0",
    'stands_in_for_the_breadth_weighting': "E183's class, for an arm in K0",
    'adds_to_the_fitted_model': "the arm falls at the fitted model, on T against both halves",
    'holds_on_the_panels': ("no held-out panel's KC-soma error worse beyond its bar (validation2 0.038, the mixtures "
                            "0.027, the APL16 somata 0.051 with APL on and 0.090 with APL off), and every band kept"),
    'improves_and_holds': ("falls, not at a stage's cost, holds on odors left out, beyond the chance of the grid, passes "
                           "the guard, holds on the panels and, in a local context, is below the family"),
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies; the others beside',
    'z': 'An identity fails (1 in 30). It stops.',
    'a': ('An arm improves and holds (1 in 25). It goes to Tom and Yang as a candidate, with its curve beside the two '
          'leads in the flies and its read at the fitted model. No base and no olfsysm default is named.'),
    'b': ('Megamat only (1 in 6). An arm falls on T against both halves and fails on odors left out, on the chance of '
          'the grid, at the guard or at a panel; the note names which.'),
    'c': ('The maps move megamat, and none toward the flies without a stage\'s cost (1 in 2), the likeliest: steep '
          'curves in small units most of all, at the boutons.'),
    'd': 'Nothing moves beyond the bar in any context (3 in 10).',
    'y': 'No olfsysm option (1 in 12): its tests fail. The letter is then read on the gains alone, and the note says so.',
    'e': ('A compartment changes what a map does (1 in 3); toward the flies (1 in 10); and specific to place (1 in '
          '20).'),
    'f': 'The halves, the thirds and the quadrants read as one APL under every map (3 in 4).',
    'g': 'A map stands in for the breadth weighting (1 in 15).',
    'h': ('On the APL16 input a steep map at the claws evens the suppression across odors (1 in 2), inside every band '
          '(1 in 4).'),
    'i': 'The sites pull apart (1 in 3): a map falls at one site and rises at the other, and "at both" hides it.',
    'j': 'A hold ends at a bound for some arm (1 in 3). It has no class.',
    'k': 'The largest fall is within the chance of the grid (4 in 5, if any arm falls).',
    'l': 'An arm adds to the fitted model (1 in 20).',
    'closes': ("With (c) or (d), and no compartment changing what a map does toward the flies, static maps from APL's "
               "activity to its inhibition are closed for megamat's stage error: as a gain and as cooperative, bounded "
               "and saturating release, at the claws and at the boutons, under one APL and in compartments from the "
               "halves to single arbor units and by glomerulus, at the family, and under one APL at the fitted model. "
               "With (y), only the gains are closed."),
}
GATES: Dict[str, dict] = {
    'other_wirings': dict(reads=19, words="at most four arms: S's four wirings, for E139's class on the eight, with "
                                          "ZC12's three missing bases"),
    'place': dict(reads=64, words="at most two arms in a compartment context whose change differs from one APL's: "
                                  "three random partitions of that size with their bases; the curve frozen over odors as "
                                  "a gain by unit under linear APL; ZH1 for an arm in the halves"),
    'coupled_units': dict(reads=12, words='at most three arms that move megamat in L0, read in L1'),
    'fitted_model_in_compartments': dict(reads=48, words="at most three arms that fall there under one APL or fall in a "
                                                         "context at the family: ZQ4, ZK64 and L0 at the fitted model, "
                                                         "bases and arms"),
    'release_threshold': dict(reads=4, words='one value (0.67 of the reference) where a P arm moved megamat most'),
    'one_number_fitted': dict(reads=48, words=("at most two arms that also hold on odors left out: three more values of "
                                               "its one free number (n at 1.5, 3 and 6; a ceiling at 1.33, 4 and 8 "
                                               "times the reference for S; 1.5, 3 and 4 times for H) on the eight "
                                               "wirings, chosen on S against half a and read on T against half b")),
    'confirmation': dict(reads=62, words=("at most two arms that pass every class before it: validation2, the mixtures "
                                          "and the APL16 input (24 reads under one APL; 30 in a local context, with its "
                                          "panel bases), and E98's stimuli on the hemibrain wiring")),
}
THRESHOLD_THR = 0.67
ONE_NUMBER: Dict[str, Tuple[float, ...]] = {'P': (1.5, 3.0, 6.0), 'S': (4.0 / 3.0, 4.0, 8.0), 'H': (1.5, 3.0, 4.0)}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read (wave A's 24 and any confirmation), with any flag posted as 'Realism flag:'. "
    "Megamat reads carry no band.",
    "Megamat's response rates are held at the base's counts on every read (0.0915 with APL on at the family, the flies' "
    "0.0915). Each read's factor on APL is reported.",
    "Measurements a curve can be held to, reported for every arm and gating nothing: the flies' APL along concentration "
    "and across odors (E98's two ratios), and the share of APL's map that is one pattern (the flies' 0.88 to 0.96; L0's "
    "0.86), each on the potential and on the mapped output.",
    "Hard to defend, named in advance: an exponent of 4 on the potential of a non-spiking neuron; a reference set at "
    "each context's own mean, which puts every curve's bend at the operating point by choice; one curve for claws and "
    "boutons; the units as before: 529 with no coupling, 54 by glomerulus, equal compartments with sharp borders.",
    "Concentrations: megamat is at 10^-3 on both sides, and no megamat number involves paa, euc or -aPine. Every APL16 "
    "read does: their model input is the ORN data within 1 log10 unit of the flies' concentrations. E98's ratios use "
    "paa at the estimates E98 names.",
)
STATEMENTS: Tuple[str, ...] = (
    "A read's model: its context's start (E171's start_of: the family's saved run for F, L0, G and the compartments, "
    "E136's A1 for A1, E161's K0 for K0 and K0L0), built as E190 builds it (E183's build_with; E187's build_context for "
    "L0, K0L0 and G; E183's build_with with a2's merged tables and E185's set_units for a compartment), the base's four "
    "unscaled APL weights (E183's base_weights of the start; no gain by glomerulus or compartment), then the map set on "
    "the built model before any simulation (a gain by E92's set_form; a curve by pyolfsysm's set_apl_curve_params).",
    "The hold: E161's hold_arm for the base and the curves; for the gains E139's form with the tied factor's bracket "
    "E136's HOLD_RANGE_DIVISIVE_APL (0.01 to 10), at both sites and at either (the entry's 'the gains take E136's wider "
    "range for the tied factor').",
    "The claws: under one APL E90's reader, E136's claw_inputs_divisive where the claws' inhibition is divided; with units "
    "kcq.apl_units' UnitsClawReader, which follows olfsysm's form (divided where apl_inh_divisive; the boutons' rates are "
    "saved after their inhibition, divided or not); in G E185's ChannelClawReader with the claws read by the same "
    "form-aware function (GChannelReader). Part I's clawsD checks the units' reading under both gains against olfsysm's "
    "claw_sims and unit potentials on two odors.",
    "Part I (keyed by this lock's sha256): 'zero' (one APL, every map off, against the family's saved megamat run on P3: "
    "E189's identity_b_record), 'L0' (against E162's U0_megamat_P3) and 'ZQ4' (against E190's ZQ4-base_megamat_P3; "
    "both E187's identity_record), 'E136' (D-c set on the family at E136's saved A2 point on P3, run at its parameters "
    "without a hold, against E136's saved read A2_megamat_P3: 0 differing counts and responses); beside, 'clawsD'. Every "
    "read waits on all four; a read in L0, K0L0 or a compartment on clawsD too; a read with the option on the option's "
    "four identities too (piece B).",
    "E190 first: before each read a lane counts E190's listed reads open to E190's lanes (neither done nor claimed; L1's "
    "only once L1's identity is exact, a2's only once a2 is open) and takes none of E191's while any is.",
    "E190's results that change what is read: a compartment context whose base E190 could not hold (a hold at a bound "
    "on a wiring of T) is not listed and not read; a partition that a2's score finds moving megamat with no gain is read "
    "first (lane_order); its random partitions are the gate 'place'; a point of E190 that improves and holds gets a new "
    "listing by amendment.",
    "The read list holds the lock's planned reads (reads.planned) and, under piece B, the gated reads by their gates' "
    "rules; nothing is listed past the cap (860) or a wave's budget.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='reference', point="'the mean of the context's base potentials over units, megamat's odors and the response "
                              "window'",
         chosen=("the mean over the base run's odors of APL's window mean (0 to 0.5 s) with APL on, as olfsysm records it "
                 "(inh_sims: under one APL APL's activity, with units their mean over units, so the mean over units and "
                 "odors of the units' potentials); on the APL16 input (wave A) the family's saved APL16 run on the "
                 "wiring, over megamat's twelve odors in it"),
         why=("the potentials a curve acts on are the run's own; a2's and L0's saved potentials are window means whose "
              "mean over units is inh_sims (kcq.apl_units checks it to 1e-9); on the APL16 input the family runs at its "
              "APL16 fit's scales, so its own run is the operating point")),
    dict(id='gain_bracket', point="'the gains take E136's wider range for the tied factor'",
         chosen="the tied APL factor's bracket 0.01 to 10 for all three gains (D-c, D-b, D-cb); the threshold's 0.1 to 10",
         why="E136's wider range is for a divided inhibition, whose scale changes units under the divisor at either site"),
    dict(id='k0_in_l0', point="'K0's base in L0'",
         chosen=("K0L0: E187's L0 build (E162's build_units at coupling 0, the hemibrain's 529 units) from K0's start "
                 "(E161's K0 run's parameters, its two counts held) with K0's four weights (E183's base_weights('K'))"),
         why="the family without its breadth weighting differs from the family only by its APL->KC weights"),
    dict(id='e190_open', point="'when E190 lists none open'",
         chosen=("E190's listed reads neither done nor claimed, among those its lanes may take now (E190's part_read's "
                 "rules for L1 and a2); a lane meeting any exits with 76 (or waits with --wait-e190)"),
         why="a read E190's lanes cannot take yet would otherwise hold E191 back for no read"),
    dict(id='option_names', point="the olfsysm option's form and names (piece O's to propose)",
         chosen=("pyolfsysm's apl_curve_claws, apl_curve_boutons, apl_curve_ref, apl_curve_n, apl_curve_ceiling (in "
                 "units of the reference) and apl_curve_thr (olfsysm 313f3a9's stub): ref * g(b), b = max((a - thr) / "
                 "(1 - thr), 0), g = b^n or ceiling b^n / (ceiling - 1 + b^n); P2, P4 n 2, 4; H n 4 ceiling 2; S n 1 "
                 "ceiling 2; the threshold arm thr 0.67"),
         why="the entry's curves in those terms: each returns the reference at a = 1"),
    dict(id='step0_e98', point="'the flies' APL through each curve, from the family's saved APL traces (E98's stimuli)'",
         chosen=("E98's B1 runs on the eight wirings (E98's own on the hemibrain wiring, E101's A3 on the others): APL's "
                 "trace with APL on; the curve at the run's own reference (its megamat odors' window mean); E98's model "
                 "response (the window mean minus the blank's) of the potential and of the mapped output; V1 (paa over "
                 "ms, the panel's estimate) and V2 (paa at 10^-5 over 10^-4), beside the flies' carrying intervals"),
         why="the traces are at the wirings' APL16 fits, whose own operating point is the right reference"),
    dict(id='step0_levers', point="the lever table's four quantities",
         chosen=("on each context's base on T (APL on, window means, odor x unit, units equally weighted): the "
                 "settled pre-odor level over the window mean; a two-way split of the table about its mean into the "
                 "odors' part, the units' part and the rest, each as an SD over the mean and as a share of the variance; "
                 "beside, the same for each curve's output at the reference, and E162's one-pattern share"),
         why="what a curve has to act on: where units and odors differ little, a curve has little to act on"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E191's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E191\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E191')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def lock_contents() -> dict:
    """The definitions the lock fixes: the entry's text, the maps, sites and arms, the contexts with their starts and
    partitions, the hold, the waves with their budgets and planned reads, the gates, part I, the readings, the bars and
    the values of record, the classes, the outcomes, realism, STATEMENTS and OPEN_POINTS, with the other experiments'
    locks' sha256 and E136's saved point."""
    E161, E184, E187 = M._e161(), M._e184(), M._e187()
    lk190 = M.require_lock(check_git=False)
    lk187 = E187.require_lock(check_git=False)
    a2 = (lk190.get(f'{M.AMENDMENT_PREFIX}{M.A2_ID}') or {}).get('contexts') or {}
    et = entry_text()
    pt = e136_point()
    planned = planned_rows()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS)), panel=PANEL, definitions=DEFINITIONS,
        maps={m: dict(words=MAP_WORDS[m], **({k: (v if np.isfinite(v) else 'inf') for k, v in CURVES[m].items()}
                                              if m in CURVES else dict(gain_form=dict(GAIN_FORM))))
              for m in MAPS},
        sites=dict(SITE_WORDS), curve_switches={s: list(v) for s, v in CURVE_SWITCHES.items()}, arms=list(ARMS),
        contexts={c: dict(start=CONTEXT_START[c], kind=CONTEXT_KIND[c], words=CONTEXT_WORDS[c],
                          **({'partition_sha256': a2[c]['sha256'], 'n': a2[c].get('n')} if c in Z_READ else {}))
                  for c in ALL_CONTEXTS},
        l0_tables_sha256=M._e162().HEMIBRAIN_TABLES_SHA256, g_context=_js((lk187.get('contexts') or {}).get('G')),
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  gain_apl_bracket=list(GAIN_APL_BRACKET),
                  targets="the start run's own two response counts (E161's family_counts)"),
        reference=DEFINITIONS['reference'],
        folds=E184.fold_odors(M._megamat_odors()), fold_seed=E184.FOLD_SEED,
        permutations=dict(n=M._e136().N_PERMS, seed=M._e136().PERM_SEED),
        waves=WAVES, read_cap=READ_CAP, drop_order=list(DROP_ORDER), gates=GATES, threshold_thr=THRESHOLD_THR,
        one_number=ONE_NUMBER, k_arms=list(K_ARMS), a_arms=list(A_ARMS),
        reads=dict(planned=[{k: r[k] for k in ('tag', 'wave', 'context', 'arm', 'panel', 'wiring', 'option')}
                            for r in planned],
                   n_planned=len(planned), n_piece_a=len(piece_a_rows()),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in WAVES}),
        identities=dict(wiring=IDENTITY_WIRING, lock=list(LOCK_IDENTITIES), claws_check=CLAWS_CHECK,
                        claws_arm=CLAWS_ARM, claws_odors=list(CLAWS_ODORS), option=list(OPTION_IDENTITIES),
                        e136_point=dict(tag=E136_POINT_TAG, file=pt['file'], sha256=pt['sha256'], params=pt['params'],
                                        params_off=pt['params_off'], z=pt['z'])),
        bars=dict(bar=BAR, se_times=SE_TIMES, stages=M.STAGE_BARS, panels=M.PANEL_BARS),
        values_of_record=dict(family_T_b=M.FAMILY_T_B, family_T_a=M.FAMILY_T_A, fitted_model=M.FITTED_MODEL,
                              flies_T_b=0.856, e136_gain_claws_T_b=1.039, l0_T_b=1.052, g_T_b=1.045,
                              e141_gain_claws_fitted=0.926, bouton_share_family=0.71, bouton_share_synapses=0.105,
                              one_pattern_flies=[0.88, 0.96], one_pattern_l0=0.86),
        classes=CLASSES, outcomes=OUTCOMES, realism=list(REALISM), statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS),
        locks=dict(e190=lk190['sha256'], e187=lk187['sha256'], e185=M._e185().require_lock()['sha256'],
                   e161=_sha256_file(E161.LOCK_PATH), e184=_sha256_file(E184.LOCK_COPY)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E191_lock.json and results/.../lock.json with the same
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
    """The committed lock (experiments/E191_lock.json committed with no uncommitted change, unless not `check_git`);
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
# step 0 (no simulation)

def decompose(X: np.ndarray) -> dict:
    """A two-way split of an odor x unit table about its mean (pure): the odors' part (each odor's mean over units
    minus the mean), the units' part (each unit's mean over odors minus the mean) and the rest; each as its SD over
    the table's mean (`sd_odors`, `sd_units`, `sd_rest`) and as a share of the summed squares about the mean
    (`share_odors`, `share_units`, `share_rest`; they sum to 1)."""
    X = np.asarray(X, dtype=float)
    m = float(X.mean())
    o = X.mean(axis=1) - m
    u = X.mean(axis=0) - m
    r = X - m - o[:, None] - u[None, :]
    ss_o, ss_u, ss_r = float(X.shape[1] * (o ** 2).sum()), float(X.shape[0] * (u ** 2).sum()), float((r ** 2).sum())
    tot = ss_o + ss_u + ss_r
    sd = (lambda v: float(np.sqrt(np.mean(v ** 2))) / m if m else np.nan)
    return dict(mean=m, n_odors=int(X.shape[0]), n_units=int(X.shape[1]), sd_odors=sd(o), sd_units=sd(u),
                sd_rest=sd(r), share_odors=ss_o / tot if tot else np.nan, share_units=ss_u / tot if tot else np.nan,
                share_rest=ss_r / tot if tot else np.nan)


def lever_row(win: pd.DataFrame, pre: Optional[pd.DataFrame]) -> List[dict]:
    """One base's lever rows (pure): linear's (the potentials) and each curve's (its output at the reference, the
    table's mean), with the pre-odor level's share of the window mean and E162's one-pattern share where there are two
    or more units."""
    from experiments.E79_apl_calyx_constraints import svd_shared
    X = win.to_numpy(dtype=float)
    ref = float(X.mean())
    rows = []
    for m in (LINEAR,) + tuple(CURVES):
        Y = X if m == LINEAR else map_potentials(m, X, ref)
        d = decompose(Y)
        lin = rows[0] if rows else d
        d.update(map=m, reference=ref,
                 pre_share=(float(pre.to_numpy(dtype=float).mean()) / ref) if (pre is not None and m == LINEAR) else None,
                 sd_odors_vs_linear=d['sd_odors'] / lin['sd_odors'] if lin['sd_odors'] else np.nan,
                 sd_units_vs_linear=d['sd_units'] / lin['sd_units'] if lin['sd_units'] else np.nan,
                 one_pattern=float(svd_shared(Y, False)[0]) if Y.shape[1] > 1 else None)
        rows.append(d)
    return rows


def base_tables(context: str, wiring: str) -> Optional[Tuple[pd.DataFrame, Optional[pd.DataFrame]]]:
    """A context's base on a wiring as (window means odor x unit, settled pre-odor means odor x unit), APL on: the units'
    saved potentials in a local context, APL's activity (one unit) under one APL; None if not saved."""
    if CONTEXT_KIND[context] == 'one':
        run = base_run(context, wiring)
        if run is None:
            return None
        a = run.conditions['on']['apl']
        pre = 'pre_settled' if 'pre_settled' in a.columns else 'pre'
        return a[['win']].rename(columns={'win': 0}), a[[pre]].rename(columns={pre: 0})
    pot = base_potentials(context, wiring)
    if pot is None:
        return None
    c, w = (pot.index.get_level_values(i) for i in (0, 1))

    def rows(window):
        return pot[(c == 'on') & (w == window)].droplevel([0, 1])
    win = rows('win')
    pre = rows('pre_settled') if (w == 'pre_settled').any() else None
    return win, (pre.reindex(index=win.index, columns=win.columns) if pre is not None else None)


def step0_levers(contexts: Sequence[str] = CONTEXTS + (FITTED, K0), log=print) -> pd.DataFrame:
    """The lever table: per context and wiring of T, the base's `lever_row`s."""
    rows = []
    for ctx in contexts:
        for w in T_WIRINGS:
            t = base_tables(ctx, w)
            if t is None:
                rows.append(dict(context=ctx, wiring=w, map=LINEAR, missing=True))
                continue
            rows += [dict(context=ctx, wiring=w, **r) for r in lever_row(*t)]
        log(f'E191 step 0 levers: {ctx}')
    return pd.DataFrame(rows)


def window_steps(t: np.ndarray, window: Tuple[float, float]) -> np.ndarray:
    return np.flatnonzero((t >= window[0] - 1e-9) & (t < window[1] - 1e-9))


def flies_ratio_rows(trace: pd.DataFrame, apl: pd.DataFrame, comparisons: Mapping[str, Tuple[str, str]],
                     blank: str, ref_odors: Sequence[str]) -> List[dict]:
    """E98's two ratios of one B1 run through each curve (pure on the run's tables): the run's reference (its
    `ref_odors`' window means), each stimulus's response as E98 reads it (the window mean minus the blank's, APL on) of
    the potential (linear) and of each curve's output, and each comparison's ratio (numerator over denominator)."""
    from kcq import stage_readings as R
    t = trace.index.to_numpy(dtype=float)
    idx = window_steps(t, R.MODEL_WINDOW)
    ref = reference_of(apl, ref_odors)
    out = []
    for m in (LINEAR,) + tuple(CURVES):
        resp = {}
        for s in {blank, *[x for ab in comparisons.values() for x in ab]}:
            A = trace[str(s)].to_numpy(dtype=float)[idx]
            resp[s] = float(map_potentials(m, A, ref).mean()) if m != LINEAR else float(A.mean())
        for name, (num, den) in comparisons.items():
            out.append(dict(map=m, comparison=name, numerator=num, denominator=den, reference=ref,
                            ratio=(resp[num] - resp[blank]) / (resp[den] - resp[blank])))
    return out


def step0_flies_apl(log=print) -> pd.DataFrame:
    """The flies' APL through each curve: E98's V1 (paa over ms, the panel's estimate) and V2 (paa at 10^-5 over
    10^-4) on the family's saved B1 runs of the eight wirings (APL on), linear and through each curve, beside the
    flies' carrying intervals (E98's c_comparisons.csv)."""
    from experiments import E98_apl_response_strength as E98
    comps = {'V1': (E98.V1_NUM, E98.V1_ESTIMATES['megamat/megamat (the panel)']), 'V2': (E98.V2_NUM, E98.V2_DEN)}
    flies = {}
    cc = pd.read_csv(H.shared_dir() / 'results' / E98.EXPERIMENT / 'c_comparisons.csv')
    for name, key in (('V1', "V1, ms's input from megamat/megamat (the panel)"),
                      ('V2', 'V2, paa at 10^-5 from validation2/diag')):
        r = cc[(cc['comparison'] == key) & (cc['reading_set'] == 'carrying')].iloc[0]
        flies[name] = (float(r['flies_lo90']), float(r['flies_hi90']), float(r['model_linear_min']),
                       float(r['model_linear_max']))
    roots = {w: E98.b1_roots() for w in ALL_WIRINGS}
    e101 = H.shared_dir().joinpath(*E98.E101_A3_ARCHIVE)
    rows = []
    for w in ALL_WIRINGS:
        trace = apl = None
        for d in list(roots[w]) + [e101]:
            d = Path(d)
            if (d / f'{w}_on_apl_trace.parquet').exists() and (d / f'{w}_on_apl.csv').exists():
                trace = pd.read_parquet(d / f'{w}_on_apl_trace.parquet')
                apl = pd.read_csv(d / f'{w}_on_apl.csv', index_col=0)
                break
        if trace is None:
            rows.append(dict(wiring=w, missing=True))
            continue
        trace.columns = [str(c) for c in trace.columns]
        for r in flies_ratio_rows(trace, apl, comps, E98.BLANK_LABEL, H.MEGAMAT12):
            lo, hi, mlo, mhi = flies[r['comparison']]
            rows.append(dict(wiring=w, **r, flies_lo90=lo, flies_hi90=hi, e98_linear_min=mlo, e98_linear_max=mhi,
                             inside=bool(lo <= r['ratio'] <= hi)))
        log(f'E191 step 0 flies APL: {w}')
    return pd.DataFrame(rows)


def e101_power() -> pd.DataFrame:
    """E101's power, of record: per ratio of the flies' set L (the carrying reading, b = 0), APL's ratio and the KC
    channel's (E101's c_x2_flies.csv), and the power p with APL's ratio = the claws' ratio^p (ln over ln)."""
    from experiments import E101_apl_vs_kc_claws as E101
    df = pd.read_csv(H.shared_dir() / 'results' / E101.EXPERIMENT / 'c_x2_flies.csv', comment='#')
    df = df[(df['reading'] == 'carrying') & (df['b_mult'] == 0.0) & (df['flies'] == 'L')]
    pat = re.compile(r'([^;:]+?):\s*([0-9.]+)\s*\[')
    rows = []
    for rid in sorted(set(df['ratio_id'])):
        apl = dict(pat.findall(str(df[(df['ratio_id'] == rid) & (df['quantity'] == 'APL')]['readings'].iloc[0])))
        kc = dict(pat.findall(str(df[(df['ratio_id'] == rid) & (df['quantity'] == 'claws')]['readings'].iloc[0])))
        for k in apl:
            if k in kc:
                a, c = float(apl[k]), float(kc[k])
                rows.append(dict(ratio_id=rid, stimulus=k.strip(), apl=a, claws=c,
                                 power=float(np.log(a) / np.log(c)) if c > 0 and c != 1 else np.nan))
    return pd.DataFrame(rows)


def score_names(loaders: Mapping[str, object], readings: Sequence[str] = ('T_b', 'T_a')) -> dict:
    """Names' megamat values at the readings (E189's `reading_scores`) beside the family's, each loader registered with
    E136 for the block, E136 writing in this experiment's folder."""
    F0, E189 = M._e136(), M._e189()
    out = dict(vals={}, level={}, common={})
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            for rd in readings:
                v, lv, cm = E189.reading_scores(F, [F0.FAMILY, *[n for n in loaders]], rd)
                out['vals'][rd], out['level'][rd], out['common'][rd] = v, lv, cm
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    return out


def base_loaders() -> Dict[str, object]:
    """The contexts' bases as loaders for E136's score functions ('<context>-base'; the family is E136's FAMILY)."""
    out = {}
    for ctx in ALL_CONTEXTS:
        if ctx == ONE or ctx == K0L0:
            continue
        out[f'{ctx}-base'] = M._run_loader(lambda w, c=ctx: base_run(c, w))
    return out


def part_step0(log=print, parts: Sequence[str] = ('levers', 'flies', 'record')) -> dict:
    """Step 0 (no simulation): the lever table (step0_levers.csv), the flies' APL through each curve
    (step0_flies_apl.csv), and of record each context's base loss on T against both halves (step0_bases.csv), the
    fold assignment and E101's power (step0_e101_power.csv); step0.json the summary."""
    t0 = time.time()
    rec = dict(time=_now(), host=_host(), **_commits())
    if 'levers' in parts:
        lv = step0_levers(log=log)
        _write_csv(lv, 'step0_levers.csv')
        ok = lv[lv['missing'].isna()] if 'missing' in lv else lv
        rec['levers'] = (ok.groupby(['context', 'map'])[['sd_odors', 'sd_units', 'sd_rest', 'share_odors', 'share_units',
                                                       'share_rest', 'pre_share', 'one_pattern']]
                         .mean().reset_index().to_dict('records'))
    if 'flies' in parts:
        fa = step0_flies_apl(log=log)
        _write_csv(fa, 'step0_flies_apl.csv')
        if 'ratio' in fa:
            rec['flies_apl'] = (fa.dropna(subset=['ratio']).groupby(['comparison', 'map'])
                                .agg(ratio_min=('ratio', 'min'), ratio_max=('ratio', 'max'),
                                     n_inside=('inside', 'sum'), flies_lo90=('flies_lo90', 'first'),
                                     flies_hi90=('flies_hi90', 'first')).reset_index().to_dict('records'))
    if 'record' in parts:
        pw = e101_power()
        _write_csv(pw, 'step0_e101_power.csv')
        rec['e101_power'] = dict(rows=pw.to_dict('records'), min=float(pw['power'].min()), max=float(pw['power'].max()))
        rec['folds'] = M._e184().fold_odors(M._megamat_odors())
        sc = score_names(base_loaders())
        rows = []
        F0 = M._e136()
        for ctx in ALL_CONTEXTS:
            n = F0.FAMILY if ctx == ONE else f'{ctx}-base'
            r = dict(context=ctx)
            for rd in ('T_b', 'T_a'):
                lvv = (sc['level'].get(rd) or {}).get(n)
                if lvv:
                    r.update({f'{rd}_{k}': v for k, v in lvv.items()})
                fc = M._e189().fall_class((sc['vals'].get(rd) or {}).get(n) or {},
                                          (sc['vals'].get(rd) or {}).get(F0.FAMILY) or {}) if ctx != ONE and lvv else {}
                r[f'{rd}_change_from_family'] = fc.get('change')
                r[f'{rd}_se'] = fc.get('se')
            rows.append(r)
        bases = pd.DataFrame(rows)
        _write_csv(bases, 'step0_bases.csv')
        rec['bases'] = bases.to_dict('records')
        rec['guard_of_record'] = _read_json(M.out_dir() / 'step0_guard.json') or None
        rec['e190_contexts'] = e190_contexts()
    rec['seconds'] = round(time.time() - t0, 1)
    old = _read_json(out_dir() / 'step0.json')
    _write_json(out_dir() / 'step0.json', dict(old, **rec))
    log(f'E191 step 0: {sorted(k for k in rec if k not in ("time", "host"))} in {rec["seconds"]:.0f} s')
    return rec


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'step0', 'identity', 'plan', 'list', 'read'))
    ap.add_argument('--which', nargs='*', default=list(LOCK_IDENTITIES) + [CLAWS_CHECK],
                    choices=LOCK_IDENTITIES + (CLAWS_CHECK,) + OPTION_IDENTITIES, help='--part identity: which')
    ap.add_argument('--step0', nargs='*', default=['levers', 'flies', 'record'], choices=('levers', 'flies', 'record'))
    ap.add_argument('--waves', nargs='*', default=None, help='--part read: only these waves')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--wait-e190', type=float, default=None,
                    help=f'--part read: while E190 lists reads open, wait this many minutes at a time (without it, exit '
                         f'{EXIT_WAIT_E190})')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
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
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves, a.wait_e190)


if __name__ == '__main__':
    main()

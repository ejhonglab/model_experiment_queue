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

Parts (CLI `--part`): lock; amend-b; step0; identity [--which ...]; plan; list; read --lane <host>-<n> [--reverse]
[--max-rss-gb G] [--wait-e190 MIN]; score; gates; variants; writeup (the write-up's tables, `part_writeup`).

Piece B: the curves in the readers (kcq.apl_units' `curve_of`, olfsysm's own `apl_curve` where the build has it; under
one APL `claw_inputs_curve`); part I's four with the option (the linear setting under one APL, in L0 and in ZQ4 against
the same saved bases; P4-cb in L0 against olfsysm's own claws); --part plan lists every planned read (the curves gated
until the option's build and its identities are in); the score (`part_score`: the classes on T, the folds by choice,
the chance of the grid, E139's class for arms read on S, wave A's bands and APL effect, the outcome letters); the gated
reads (amendment b, `part_gates`, in read_list_gated.csv so that a lane at piece A's commit never meets one); the
variants for the archive.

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
import contextlib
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
# the gated reads' curves (amendment b): the release threshold at 0.67 of the reference, and the one number fitted's
# three more values (n for P; the ceiling for S and H), named by the value ('p' for the point)
INF = float('inf')
GATED_CURVES: Dict[str, Dict[str, float]] = {
    'T67': dict(n=1.0, ceiling=INF, thr=0.67),
    'P1p5': dict(n=1.5, ceiling=INF, thr=0.0), 'P3': dict(n=3.0, ceiling=INF, thr=0.0),
    'P6': dict(n=6.0, ceiling=INF, thr=0.0),
    'S1p33': dict(n=1.0, ceiling=4.0 / 3.0, thr=0.0), 'S4': dict(n=1.0, ceiling=4.0, thr=0.0),
    'S8': dict(n=1.0, ceiling=8.0, thr=0.0),
    'H1p5': dict(n=4.0, ceiling=1.5, thr=0.0), 'H3': dict(n=4.0, ceiling=3.0, thr=0.0),
    'H4': dict(n=4.0, ceiling=4.0, thr=0.0),
}
ALL_CURVES: Dict[str, Dict[str, float]] = dict(CURVES, **GATED_CURVES)
# the one number fitted's values by the arm's map (the entry's: n for P2 and P4; the ceiling for S and H)
ONE_NUMBER_MAPS: Dict[str, Tuple[str, ...]] = {'P2': ('P1p5', 'P3', 'P6'), 'P4': ('P1p5', 'P3', 'P6'),
                                               'S': ('S1p33', 'S4', 'S8'), 'H': ('H1p5', 'H3', 'H4')}
# a curve at its linear setting (part I with the option: both switches on, the reference alone)
LIN = 'LIN'
LIN_ARM = 'LIN-cb'
# an arm's curve frozen over odors as a gain by compartment under linear APL (gate 'place'): 'FZ<map>-<site>'
FROZEN = 'FZ'


def _map_ok(m: str, s: str) -> bool:
    if s not in SITES:
        return False
    if m in MAPS or m in GATED_CURVES:
        return True
    if m == LIN:
        return s == 'cb'
    return m.startswith(FROZEN) and m[len(FROZEN):] in CURVES


def arm_name(map_: str, site: str) -> str:
    """'<map>-<site>', e.g. 'P4-c', 'D-cb' (the gated reads' 'T67-b', 'S4-c', 'FZP4-c')."""
    if not _map_ok(str(map_), str(site)):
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


def is_frozen(arm: str) -> bool:
    return arm != LINEAR and parse_arm(arm)[0].startswith(FROZEN)


def frozen_source(arm: str) -> str:
    """The arm whose curve a frozen arm holds ('FZP4-c' -> 'P4-c')."""
    m, s = parse_arm(arm)
    return arm_name(m[len(FROZEN):], s)


def needs_option(arm: str) -> bool:
    """Whether an arm needs olfsysm's curve option (every curve, and the linear setting of part I; not the gain, the
    base or a frozen curve, which is a gain by compartment under linear APL)."""
    if arm == LINEAR:
        return False
    m = parse_arm(arm)[0]
    return m in ALL_CURVES or m == LIN


# ---------------------------------------------------------------------------
# the contexts

ONE = 'F'
Z_READ: Tuple[str, ...] = ('ZH2', 'ZR3', 'ZQ4', 'ZC12', 'ZK64')
# waves D and M: one APL, the compartments, L0 and G, in the entry's order
CONTEXTS: Tuple[str, ...] = (ONE,) + Z_READ + ('L0', 'G')
FITTED = 'A1'
K0 = 'K0'
K0L0 = 'K0L0'
# the gated reads' contexts (amendment b): ZH1, a2's random partitions, L1 (L0's units at coupling 1, E190's a1 build),
# and the fitted model inside ZQ4, ZK64 and L0 (A1's start, weights and kwargs with the compartments' tables)
Z_RANDOM: Tuple[str, ...] = tuple(c for c in M.Z_CONTEXTS if c.startswith('ZD'))
COUPLED = 'L1'
A1_LOCAL: Dict[str, str] = {'A1ZQ4': 'ZQ4', 'A1ZK64': 'ZK64', 'A1L0': 'L0'}
GATED_CONTEXTS: Tuple[str, ...] = ('ZH1',) + Z_RANDOM + (COUPLED,) + tuple(A1_LOCAL)
ALL_CONTEXTS: Tuple[str, ...] = CONTEXTS + (FITTED, K0, K0L0) + GATED_CONTEXTS
# each context's start (E171's base: its saved run and parameters) and kind of build
CONTEXT_START: Dict[str, str] = dict({c: 'F' for c in CONTEXTS + ('ZH1',) + Z_RANDOM + (COUPLED,)},
                                     **{FITTED: 'A1', K0: 'K', K0L0: 'K'}, **{c: 'A1' for c in A1_LOCAL})
CONTEXT_KIND: Dict[str, str] = dict({ONE: 'one', FITTED: 'one', K0: 'one', 'L0': 'units', K0L0: 'units',
                                     'G': 'channels', COUPLED: 'coupled', 'A1L0': 'unit_tables'},
                                    **{z: 'zone' for z in Z_READ + ('ZH1',) + Z_RANDOM + ('A1ZQ4', 'A1ZK64')})
# a zone context's partition (a2's context whose merged tables it takes)
ZONE_OF: Dict[str, str] = dict({z: z for z in Z_READ + ('ZH1',) + Z_RANDOM}, A1ZQ4='ZQ4', A1ZK64='ZK64')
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
    'ZH1': M.CONTEXT_WORDS['ZH1'], **{z: M.CONTEXT_WORDS[z] for z in Z_RANDOM},
    COUPLED: "L0's units at coupling 1 (E162's U1; E190's a1 build, `build_coupled`)",
    'A1ZQ4': "the fitted model with APL as ZQ4's compartments (A1's build, a2's merged tables, zero coupling)",
    'A1ZK64': "the fitted model with APL as ZK64's compartments (A1's build, a2's merged tables, zero coupling)",
    'A1L0': "the fitted model with APL as the 529 uncoupled arbor units (A1's build, E162's tables through E185's "
            "set_units, as a2's Zunits identity reads L0)",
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
                                 'option', 'listed', 'listed_host', 'listed_commit', 'gate')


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
    """The `apl_curve_*` parameters (pyolfsysm.mb_model's APL_CURVE_PARAMS) of a curve arm at a reference (the linear
    setting LIN_ARM: both switches and the reference alone)."""
    m, s = parse_arm(arm)
    out: Dict[str, object] = {k: True for k in CURVE_SWITCHES[s]}
    out['apl_curve_ref'] = float(ref)
    if m == LIN:
        return out
    if m not in ALL_CURVES:
        raise ValueError(f'{arm}: not a curve')
    c = ALL_CURVES[m]
    out.update(apl_curve_n=float(c['n']), apl_curve_thr=float(c['thr']))
    if np.isfinite(c['ceiling']):
        out['apl_curve_ceiling'] = float(c['ceiling'])
    return out


def curve_values(map_: str, a) -> np.ndarray:
    """g(a) of a curve (pure; pyolfsysm's numpy port at reference 1): what a claw or bouton receives over the reference,
    at a potential a times the reference."""
    from pyolfsysm.mb_model import apl_curve
    c = ALL_CURVES[map_]
    return apl_curve(np.asarray(a, dtype=float), ref=1.0, n=c['n'], ceiling=c['ceiling'], thr=c['thr'])


def map_potentials(map_: str, A, ref: float) -> np.ndarray:
    """What a curve delivers for potentials `A` at the reference `ref` (pure; pyolfsysm's port): ref * g(A / ref);
    the potential itself (clipped at 0) for the gain, the base and the linear setting."""
    A = np.asarray(A, dtype=float)
    if map_ not in ALL_CURVES:
        return np.maximum(A, 0.0)
    from pyolfsysm.mb_model import apl_curve
    c = ALL_CURVES[map_]
    return apl_curve(A, ref=float(ref), n=c['n'], ceiling=c['ceiling'], thr=c['thr'])


# ---------------------------------------------------------------------------
# a context's base and reference

def _own_base_tag(context: str, wiring: str) -> str:
    return read_tag(context, LINEAR, PANEL, wiring)


def base_run(context: str, wiring: str, panel: str = PANEL):
    """A context's base: its linear read with no gain on the wiring (E190's saved: the family's saved run under one
    APL, E187's saved L0 and G bases, else E190's base read there, a2's compartment bases, E162's U1 for L1; E171's
    starts for A1 and K0; E191's own base read for K0L0, the fitted model inside compartments and any base E190 has
    not read); None if absent."""
    E171, E187 = M._e171(), M._e187()
    kind = CONTEXT_KIND[context]
    if kind == 'one':
        try:
            return E171.start_of(CONTEXT_START[context], wiring, panel)[1]
        except (FileNotFoundError, ValueError):
            return None
    if panel != PANEL:
        return load_run(read_tag(context, LINEAR, panel, wiring))
    if context in ('L0', 'G'):
        r = E187.saved_base_run(context, wiring)
        return r if r is not None else M.load_run(M.read_tag(context, 'base', PANEL, wiring))
    if context == COUPLED:
        try:
            r = M.context_base_run(COUPLED, wiring)
        except (FileNotFoundError, ValueError):
            r = None
        return r if r is not None else load_run(_own_base_tag(context, wiring))
    if context in ZONE_OF and CONTEXT_START[context] == 'F':
        r = M.load_run(M.read_tag(context, 'base', PANEL, wiring))
        return r if r is not None else load_run(_own_base_tag(context, wiring))
    return load_run(_own_base_tag(context, wiring))


def base_potentials(context: str, wiring: str) -> Optional[pd.DataFrame]:
    """A local context's base's units' potentials (rows condition, window, odor; columns the units), as saved; None
    under one APL or if absent."""
    if CONTEXT_KIND[context] == 'one':
        return None
    cands = []
    if context in ('L0', 'G'):
        p = M._e187().saved_potentials(context, wiring)
        if p is not None:
            return p
    if context == COUPLED:
        E162 = M._e162()
        cands.append((E162.read_tag(M.COUPLED[COUPLED], M._e187().L0_TABLES, PANEL, wiring), E162.read_dirs()))
    if context in ('L0', 'G', COUPLED) or (context in ZONE_OF and CONTEXT_START[context] == 'F'):
        cands.append((M.read_tag(context, 'base', PANEL, wiring), M.read_dirs()))
    cands.append((_own_base_tag(context, wiring), read_dirs()))
    for tag, dirs in cands:
        q = _saved_potentials_of(tag, dirs)
        if q is not None:
            return q
    return None


def _saved_potentials_of(tag: str, dirs: Sequence[Path]) -> Optional[pd.DataFrame]:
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
    base's run; on another panel the base's run on that panel over megamat's odors in it (the APL16 input's twelve),
    or over all its odors where it has none (amendment b)."""
    run = base_run(context, wiring, panel)
    if run is None:
        raise FileNotFoundError(f"{context}'s base on {wiring} ({panel}) is not saved")
    apl = run.conditions['on']['apl']
    if panel == PANEL:
        return reference_of(apl)
    own = [o for o in H.MEGAMAT12 if o in set(map(str, apl.index))]
    return reference_of(apl, own or None)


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
    `set_form`, a curve (and the linear setting LIN_ARM) by pyolfsysm's `set_apl_curve_params` at `ref` (refused without
    the option's build); the base and a frozen curve (a gain by compartment under linear APL, in the weights) set
    nothing (and check the model is linear). Returns the record."""
    mp, _, _ = built.vars()
    if arm == LINEAR or is_frozen(arm):
        if bool(mp.kc.apl_inh_divisive) or bool(mp.pn.bouton_inh_divisive) or \
                bool(getattr(mp.kc, 'apl_curve_claws', False)) or bool(getattr(mp.kc, 'apl_curve_boutons', False)):
            raise RuntimeError(f'{arm}: a linear read on a model that is not linear')
        return dict(arm=arm)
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
    if 'b' in s and not bool(mp.pn.preset_wAPLPN):
        raise RuntimeError(f"{arm}: a curve at the boutons needs the boutons' APL weights")
    set_apl_curve_params(mp, p)
    return dict(arm=arm, **p)


class _GReaderFactory:
    cls = None


def g_reader(inner):
    """G's claw reader following the run's form: E185's `ChannelClawReader` (the units' drive factored and checked)
    whose claws are read with kcq.apl_units' form-aware `claw_inputs_units` (divisive where the run's claws are, through
    the run's curve at the claws where it has one)."""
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
                        return AU.claw_inputs_units(Wm, b, u[:, idx - 1], wk, apl_kc, divisive=step.kc_div,
                                                    curve=step.claw_curve)
                    return reader
                return odor_reader
        _GReaderFactory.cls = GChannelReader
    return _GReaderFactory.cls(inner.mix, inner.claw_unit, inner.bouton_unit, inner.seed)


def claw_inputs_curve(W: np.ndarray, boutons: np.ndarray, inh: np.ndarray, wAPLKC: np.ndarray, curve,
                      divisive: bool = False) -> np.ndarray:
    """The claws' net drive under one APL with APL's potential through olfsysm's curve (`curve`, kcq.apl_units'
    `curve_of`): wiring x bouton rate at step t minus (or, `divisive`, divided by 1 plus) the claw's scaled APL weight
    times the curve of APL's activity at step t - 1, clipped at 0 (E90's `claw_inputs` and E136's
    `claw_inputs_divisive` with the curve)."""
    x = W @ boutons
    i = np.outer(np.asarray(wAPLKC, dtype=float).ravel(), curve(np.asarray(inh, dtype=float).ravel()))
    if divisive:
        np.maximum(i, 0.0, out=i)
        x /= 1.0 + i
    else:
        x -= i
    np.maximum(x, 0.0, out=x)
    return x


def one_apl_reader(arm: str, mp=None):
    """The claw reader of a read under one APL: E90's subtractive one (None) unless the claws' inhibition is divided
    (E136's `claw_inputs_divisive`) or curved (`claw_inputs_curve` with olfsysm's curve of the built model's `mp`)."""
    if arm == LINEAR or is_frozen(arm):
        return None
    m, s = parse_arm(arm)
    if m == GAIN:
        return M._e136().claw_inputs_divisive if 'c' in s else None
    if 'c' not in s:
        return None
    if mp is None:
        raise ValueError(f'{arm}: the curve reader needs the built model')
    curve = AU.curve_of(mp, 'claws')
    if curve is None:
        raise RuntimeError(f"{arm}: the model's curve at the claws is not set")
    div = AU.claws_divisive(mp)

    def reader(W, boutons, inh, wAPLKC):
        return claw_inputs_curve(W, boutons, inh, wAPLKC, curve, div)
    reader.__name__ = f'claw_inputs_curve_{arm}'
    return reader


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
    place); G E187's `build_context('G', ...)` after its `context_check`; a compartment context E183's `build_with` of
    its start and a2's merged tables (E185's `set_units`, zero coupling); A1L0 A1's `build_with` and E162's 529-unit
    tables (a2's `unit_tables`) the same way; L1 E190's `build_coupled` at coupling 1. Returns (built, G's E185 reader
    or None, build record or None)."""
    E183, E185, E187 = M._e183(), M._e185(), M._e187()
    kind = CONTEXT_KIND[context]
    if kind == 'one':
        return build_panel(CONTEXT_START[context], wiring, panel, params, weights), None, None
    if panel != PANEL:
        raise NotImplementedError(f'{context}: a panel path in a local context is written only when a gate opens it')
    if kind == 'units':
        built, _, rec = E187.build_context('L0', wiring, params, weights, W)
        return built, None, rec
    if kind == 'channels':
        lk185 = E187.context_check('G', E187.require_lock(check_git=False))
        built, reader, rec = E187.build_context('G', wiring, params, weights, W, lk185)
        return built, reader, rec
    if kind == 'coupled':
        built, _, rec = M.build_coupled(M.COUPLED[COUPLED], wiring, params, weights)
        return built, None, rec
    lock190 = lock190 if lock190 is not None else M.require_lock(check_git=False)
    built = E183.build_with(CONTEXT_START[context], wiring, dict(params), weights)
    if kind == 'unit_tables':
        rec = E185.set_units(built, _a2().unit_tables())
        rec.update(context=context, tables_are_e162s=rec['tables_sha256'] == M._e162().HEMIBRAIN_TABLES_SHA256)
        return built, None, rec
    z = ZONE_OF[context]
    rec = E185.set_units(built, _a2().context_tables(z, lock190))
    rec.update(context=context, partition=z, partition_sha256=_a2().context_record(z, lock190)['sha256'])
    return built, None, rec


def check_form(built, form: Mapping) -> None:
    """RuntimeError unless the built model's olfsysm parameters still hold the map `apply_arm` set (after its runs: a
    simulator that set them back would leave the claws read with a map olfsysm did not use)."""
    mp, _, _ = built.vars()
    have = dict(apl_inh_divisive=bool(mp.kc.apl_inh_divisive), bouton_inh_divisive=bool(mp.pn.bouton_inh_divisive),
                **{k: getattr(mp.kc, k) for k in ('apl_curve_claws', 'apl_curve_boutons', 'apl_curve_ref',
                                                   'apl_curve_n', 'apl_curve_ceiling', 'apl_curve_thr')
                   if hasattr(mp.kc, k)})
    want = {k: v for k, v in form.items() if k in have}
    if 'form' not in form and not any(str(k).startswith('apl_curve') for k in form):
        want.update(apl_inh_divisive=False, bouton_inh_divisive=False)
        want.update({k: False for k in ('apl_curve_claws', 'apl_curve_boutons') if k in have})
    bad = {k: (have[k], v) for k, v in want.items() if have[k] != v}
    if bad:
        raise RuntimeError(f"the model's map changed during its runs (have, set): {bad}")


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
    mp, _, _ = built.vars()
    reader = (one_apl_reader(arm, mp) if kind == 'one' else g_reader(inner) if kind == 'channels'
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
    check_form(built, form)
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


def frozen_gains(context: str, arm: str, wiring: str) -> Tuple[pd.Series, dict]:
    """A frozen curve's log-gains by compartment (pure on the saved runs): the source arm's curve as it acted in its
    own read in the compartment context on the wiring, averaged over odors, as a gain on each compartment's output under
    linear APL: ln of the mean over megamat's odors of the curve's output over the mean of the potential (APL on, the
    response window), clipped to +-ln 4 (E190's S_MAX). Returns (the log-gains by compartment, a record)."""
    src = frozen_source(arm)
    tag = read_tag(context, src, PANEL, wiring)
    pot = _saved_potentials_of(tag, read_dirs())
    run = load_run(tag)
    if pot is None or run is None:
        raise FileNotFoundError(f'{tag}: the frozen curve needs its source read')
    ref = float((run.info or {}).get('reference'))
    c, w = (pot.index.get_level_values(i) for i in (0, 1))
    win = pot[(c == 'on') & (w == 'win')].droplevel([0, 1])
    X = win.to_numpy(dtype=float)
    Y = map_potentials(parse_arm(src)[0], X, ref)
    with np.errstate(divide='ignore', invalid='ignore'):
        g = np.log(Y.mean(axis=0) / X.mean(axis=0))
    g = np.where(np.isfinite(g), g, 0.0)
    clipped = int((np.abs(g) > M.S_MAX).sum())
    g = np.clip(g, -M.S_MAX, M.S_MAX)
    return (pd.Series(g, index=pd.Index(np.arange(len(g)), name='compartment')),
            dict(source=tag, reference=ref, n_clipped=clipped, gain_min=float(np.exp(g.min())),
                 gain_max=float(np.exp(g.max()))))


def arm_weights(context: str, arm: str, wiring: str, lock190: Optional[Mapping] = None):
    """A read's four unscaled weights: its start's base weights (E183's `base_weights`; no gain by glomerulus or by
    compartment), with a frozen curve's gains by compartment at its sites (a2's `zone_weights` on the context's
    partition: APL->claw for c, APL->bouton for b). Returns (weights, base weights, W, factor record)."""
    E183 = M._e183()
    bw, W = E183.base_weights(CONTEXT_START[context], wiring)
    w = {c: bw[c] for c in E183.CELLS}
    if not is_frozen(arm):
        return w, bw, W, dict(parts=[], cells=[])
    if context not in ZONE_OF:
        raise ValueError(f'{arm}: a frozen curve is read in a compartment context')
    g, rec = frozen_gains(context, arm, wiring)
    lock190 = lock190 if lock190 is not None else M.require_lock(check_git=False)
    s = parse_arm(arm)[1]
    zs = {('zaplclaw' if x == 'c' else 'zaplbouton'): _a2().ZProfile(partition=ZONE_OF[context], scores=g)
          for x in (('c', 'b') if s == 'cb' else (s,))}
    w, parts = _a2().zone_weights(w, zs, lambda z: _a2().context_tables(z, lock190))
    return w, bw, W, dict(parts=parts, cells=sorted({p['cell'] for p in parts}), frozen=rec)


def arm_reference(row: Mapping) -> Optional[float]:
    """A curve read's reference: its context's on its wiring and panel (the linear setting's too); None otherwise."""
    arm = str(row['arm'])
    if arm == LINEAR or not needs_option(arm):
        return None
    return reference(str(row['context']), str(row['wiring']), str(row['panel']))


def run_read(row: Mapping, lock190: Optional[Mapping] = None) -> dict:
    """One listed read without claiming or saving: its weights (`arm_weights`) through `hold_and_run_arm` (a curve at
    its context's reference, `arm_reference`); adds 'weights', 'base_weights', 'W', 'factor_record' and 'reference'."""
    context, arm, wiring, panel = str(row['context']), str(row['arm']), str(row['wiring']), str(row['panel'])
    w, bw, W, frec = arm_weights(context, arm, wiring, lock190)
    ref = arm_reference(row)
    rr = hold_and_run_arm(context, wiring, panel, arm, w, W, f"E191 {row['tag']}", ref=ref, lock190=lock190)
    rr.update(weights=w, base_weights=bw, W=W, factor_record=frec, reference=ref)
    return rr


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

READ_LIST = 'read_list.csv'


READ_LIST_GATED = 'read_list_gated.csv'
GATED = 'gated'


def _read_list_file(name: str) -> pd.DataFrame:
    p = out_dir() / name
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def read_list() -> pd.DataFrame:
    """read_list.csv and the gated reads' read_list_gated.csv after it (the folder made `fresh` first), every column as
    text but 'order'. The gated reads are kept in a file of their own, so that a lane at piece A's commit, which reads
    read_list.csv alone, never meets one."""
    fresh(out_dir())
    main, g = _read_list_file(READ_LIST), _read_list_file(READ_LIST_GATED)
    if not len(g):
        return main
    return pd.concat([main, g], ignore_index=True) if len(main) else g


def append_reads(rows: Sequence[dict], cap: int = READ_CAP, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to the read list after the last (the gated wave's to read_list_gated.csv; a tag already listed is kept
    as it is), refusing past the cap or a wave's budget, over both files. Returns the list (both)."""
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
        r.update(order=start + i, option=str(bool(r['option'] in (True, 'True'))), **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    if len(df) > int(cap) or over:
        raise RuntimeError(f"the read list would pass the cap ({len(df)} of {cap}) or a wave's budget ({over})")
    for name, sel in ((READ_LIST, df['wave'] != GATED), (READ_LIST_GATED, df['wave'] == GATED)):
        if not any((r['wave'] == GATED) == (name == READ_LIST_GATED) for r in new):
            continue
        cols = [c for c in LIST_COLUMNS if name == READ_LIST_GATED or c != 'gate']
        tmp = out_dir() / f'.{name}.{_host()}.{os.getpid()}.tmp'
        df[sel][cols].to_csv(tmp, index=False)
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


def own_base_needed(row: Mapping, done190: Optional[set] = None) -> Optional[str]:
    """The tag of the E191 base read a read waits on (pure on the done sets), or None: a curve needs its context's
    reference, and a read in a context whose base is E191's own (K0L0, the fitted model inside compartments, a
    compartment base E190 has not read, a panel in a local context) is compared with it; under one APL, in L0, G and L1
    the bases are saved."""
    ctx, arm, w, panel = str(row['context']), str(row['arm']), str(row['wiring']), str(row['panel'])
    if arm == LINEAR or CONTEXT_KIND[ctx] == 'one' or (ctx in ('L0', 'G', COUPLED) and panel == PANEL):
        return None
    if not (needs_option(arm) or is_frozen(arm) or str(row.get('wave', '')) == 'gated'):
        return None
    if ctx in ZONE_OF and CONTEXT_START[ctx] == 'F' and panel == PANEL and \
            M.read_tag(ctx, 'base', PANEL, w) in (done190 or set()):
        return None
    return read_tag(ctx, LINEAR, panel, w)


def row_ready(row: Mapping, lock: Mapping, option: Optional[bool] = None, done: Optional[set] = None,
              done190: Optional[set] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not: part I's identities of the lock exact (outcome (z) stops
    everything); a read with units (L0, K0L0, A1L0, L1, a compartment) the units' claws check (`clawsD`) exact; a read
    that needs the olfsysm option the option's build installed and the option's identities exact; a read that waits on
    an E191 base (`own_base_needed`) or, a frozen curve, on its source read, that read done; the identities of record it
    stands on (`identities_of_record`)."""
    if identity_state(lock) != 'exact':
        return False, f'part I is {identity_state(lock)}'
    ctx, arm = str(row['context']), str(row['arm'])
    if CONTEXT_KIND[ctx] in ('units', 'zone', 'unit_tables', 'coupled') and \
            identity_state(lock, (CLAWS_CHECK,)) != 'exact':
        return False, 'the units\' claws check (clawsD) is not exact'
    if arm != LINEAR and needs_option(arm):
        if not (option_built() if option is None else option):
            return False, "olfsysm's curve option is not built here"
        if identity_state(lock, OPTION_IDENTITIES) != 'exact':
            return False, "the option's identities are not exact"
    need = own_base_needed(row, done190)
    if need is not None and need not in (done or set()):
        return False, f'{need} is not read'
    if is_frozen(arm):
        src = read_tag(ctx, frozen_source(arm), str(row['panel']), str(row['wiring']))
        if src not in (done or set()):
            return False, f'{src} is not read'
    for k, st in identities_of_record(row).items():
        if st != 'exact':
            return False, f'{k} is {st}'
    return True, ''


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I: E190's part I for G (its path); E171's of A1 for A1 and
    the fitted model inside compartments, E183's of K for K0 and K0L0, E183's panel identity for the family on another
    panel (E190's `identities_of_record`); E190's L1 identity for L1."""
    ctx, panel = str(row['context']), str(row['panel'])
    if ctx == 'G':
        return {'E190 part I': M.identity_state(M.require_lock(check_git=False))}
    if ctx == COUPLED:
        return {'E190 L1': M.identity_state(M.require_lock(check_git=False), (M.L1_IDENTITY,))}
    if ctx in (FITTED, K0) or (ctx == ONE and panel != PANEL):
        return M.identities_of_record(dict(context=ctx, panel=panel))
    if ctx in A1_LOCAL:
        return M.identities_of_record(dict(context=FITTED, panel=PANEL))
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
    panel and wiring, or a gated read under a lock that holds amendment b, listed by its gate (gates.json: the gate and
    its tags, `part_gates`)."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    gates = None
    for r in rl.to_dict('records'):
        if r['wave'] == GATED:
            if B_KEY not in lock:
                raise RuntimeError(f"{r['tag']}: a gated read under a lock without amendment b")
            gates = _read_json(gates_path()) if gates is None else gates
            g = (gates.get('gates') or {}).get(str(r.get('gate', '')))
            if not g or r['tag'] not in set(g.get('tags') or []):
                raise RuntimeError(f"{r['tag']}: a gated read that its gate did not list")
            parse_tag(r['tag'])
            continue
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
    ok, why = row_ready(row, lock, done=done, done190=set(M.reads_table()['tag'].astype(str)))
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
        if B_KEY not in lock:
            rl = rl[rl['wave'] != GATED]
        if waves:
            rl = rl[rl['wave'].isin(waves)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        done190 = set(M.reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        rows = lane_order(rows, e190_contexts())
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock, opt, done, done190)[0]]
        if not todo:
            held = len(rows) - len(todo)
            if held:
                log(f'E191 lane {lane}: {held} listed reads not ready here '
                    f'({row_ready(rows[0], lock, opt, done, done190)[1]})')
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


def part_plan(log=print, rows: Optional[Sequence[dict]] = None) -> pd.DataFrame:
    """Lists the lock's planned reads (no simulation), in its order: wave D and the reads of waves F and K without the
    option (piece A's 120), then the curves of waves M, F, K and A, which a lane takes only once the option's build and
    its identities are in (`row_ready`); a compartment context whose base E190 could not hold is not listed."""
    lock = require_lock()
    ctxs = e190_contexts()
    allr = list(rows) if rows is not None else piece_a_rows() + [r for r in planned_rows() if r['option']]
    keep = [r for r in allr if (ctxs.get(r['context']) or {}).get('held') is not False]
    dropped = sorted({r['context'] for r in allr} - {r['context'] for r in keep})
    rl = append_reads(keep)
    check_listed(rl, lock)
    log(f'E191 plan: {len(rl)} reads listed ({rl.groupby("wave").size().to_dict()}); contexts not read (base not held '
        f'in a2): {dropped or "none"}; the option built here: {option_built()}')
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


def identity_local(context: str, arm: str = LINEAR) -> dict:
    """'L0' or 'ZQ4' (with the option 'linL0', 'linZQ4': the linear setting LIN_ARM): the path in the context on P3
    against its saved base (E162's U0, E190's ZQ4-base; E187's `identity_record`: 0 differing counts and responses, the
    held parameters the saved read's)."""
    E187 = M._e187()
    if context == 'L0':
        saved, pot = E187.saved_base_run('L0', IDENTITY_WIRING), E187.saved_potentials('L0', IDENTITY_WIRING)
    else:
        tag = M.read_tag(context, 'base', PANEL, IDENTITY_WIRING)
        saved, pot = M.load_run(tag), _saved_potentials_of(tag, M.read_dirs())
    if saved is None:
        raise FileNotFoundError(f'{context}: no saved base read on {IDENTITY_WIRING}')
    rr = run_read(dict(_row('I', context, arm, IDENTITY_WIRING), tag=f'E191 identity {context} {arm}'))
    rec = dict(E187.identity_record(rr, saved, context, pot), arm=arm, form=rr['form'], reference=rr['reference'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    gc.collect()
    return rec


def identity_lin_one() -> dict:
    """'linF' (the option): the linear setting (both switches on, the reference alone) under one APL on P3 against the
    family's saved megamat run (E189's `identity_b_record`)."""
    rr = run_read(dict(_row('I', ONE, LIN_ARM, IDENTITY_WIRING), tag='E191 identity linF'))
    rec = dict(M._e189().identity_b_record(rr, True), form=rr['form'], reference=rr['reference'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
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
        x = AU.claw_inputs_units(Wm, b[:, ok], u[:, ok - 1], wk, rv.kc.wAPLKC_units, divisive=step.kc_div,
                                 curve=step.claw_curve)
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


CURVE_CHECK_ARM = 'P4-cb'

IDENTITY_FUNCS = {
    'zero': identity_zero, 'L0': lambda: identity_local('L0'), 'ZQ4': lambda: identity_local('ZQ4'),
    'E136': identity_e136, CLAWS_CHECK: lambda: claws_check(CLAWS_ARM),
    'linF': identity_lin_one, 'linL0': lambda: identity_local('L0', LIN_ARM),
    'linZQ4': lambda: identity_local('ZQ4', LIN_ARM),
    'curveL0': lambda: claws_check(CURVE_CHECK_ARM, ref=reference('L0', IDENTITY_WIRING)),
}


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those either was amended from (E190's `_lock_chain`)."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def part_identity(which: Sequence[str] = LOCK_IDENTITIES + (CLAWS_CHECK,), write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends, merged with the others' records made
    under the same lock."""
    lock = require_lock()
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    if any(k in OPTION_IDENTITIES for k in which) and not option_built():
        raise RuntimeError("the option's identities need olfsysm's curve option built here (option_built)")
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


# E101's leads (the flies' APL against their KC claws): r1, pa over ms, and r3, paa at 10^-5 over 10^-4 (r2 beside)
E101_LEADS: Tuple[str, ...] = ('r1', 'r3')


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


@contextlib.contextmanager
def registered(loaders: Mapping[str, object]):
    """E136's module (measure strength, E139's `e136`) with `loaders` registered as its variants and its outputs in this
    experiment's folder, for the block."""
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            yield F
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)


def score_names(loaders: Mapping[str, object], readings: Sequence[str] = ('T_b', 'T_a')) -> dict:
    """Names' megamat values at the readings (E189's `reading_scores`) beside the family's, each loader registered with
    E136 for the block, E136 writing in this experiment's folder."""
    F0, E189 = M._e136(), M._e189()
    out = dict(vals={}, level={}, common={})
    with registered(loaders) as F:
        for rd in readings:
            v, lv, cm = E189.reading_scores(F, [F0.FAMILY, *[n for n in loaders]], rd)
            out['vals'][rd], out['level'][rd], out['common'][rd] = v, lv, cm
    return out


def base_loaders(contexts: Sequence[str] = CONTEXTS + (FITTED, K0, K0L0)) -> Dict[str, object]:
    """The contexts' bases as loaders for E136's score functions ('<context>-base'; the family is E136's FAMILY)."""
    out = {}
    for ctx in contexts:
        if ctx == ONE:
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
        lead = pw[pw['ratio_id'].isin(E101_LEADS)]
        rec['e101_power'] = dict(rows=pw.to_dict('records'), leads=list(E101_LEADS), min=float(lead['power'].min()),
                                 max=float(lead['power'].max()))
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
# the score (no simulation): entries, the folds by choice, the chance of the grid, the classes and the letters

def name_of(context: str, arm: str) -> str:
    """An arm's (or a base's) name for E136's score functions: '<context>-<arm>', the family E136's FAMILY."""
    return M._e136().FAMILY if (context == ONE and arm == LINEAR) else f'{context}-{arm}'


def loader_of(context: str, arm: str):
    """E136's loader of an arm's runs (its base's for LINEAR) by panel and wiring."""
    def load(pt, claw_after: bool = False):
        if arm == LINEAR:
            return base_run(context, pt.wiring, pt.panel)
        return load_run(read_tag(context, arm, pt.panel, pt.wiring))
    return load


def entries_dir() -> Path:
    d = out_dir() / 'entries'
    d.mkdir(parents=True, exist_ok=True)
    return d


def entry_values(context: str, arm: str, wiring: str, half: str) -> Optional[np.ndarray]:
    """A read's (or a base's) strength entries against a half's references ('fit' half a, 'held' half b), aligned to
    E184's `base_frame(half)` (E184's `read_entries`), cached in results/.../entries/<tag>_<half>.parquet; None while
    the run is not saved."""
    E184 = M._e184()
    E0 = E184.base_frame(half)
    tag = read_tag(context, arm, PANEL, wiring)
    p = entries_dir() / f'{tag}_{half}.parquet'
    if p.exists():
        return pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
    run = loader_of(context, arm)(SimpleNamespace(panel=PANEL, wiring=wiring))
    if run is None:
        return None
    E = E184.read_entries({wiring: run}, half, stages=E0.stages)
    v = E.frame[wiring].reindex(E0.frame.index)
    M._put_parquet(pd.DataFrame({'value': v}), p)
    return v.to_numpy(dtype=float)


def residual_matrix(values: Sequence[np.ndarray], E, mean: Optional[np.ndarray] = None) -> np.ndarray:
    """The weighted residuals (wirings x entries) of each wiring's values against a reference's means (E184's
    `residuals`, each wiring weighted by its own entries, as its stage error is)."""
    return np.vstack([M._e184().residuals(E, v, mean=mean) for v in values])


def err_of(R: np.ndarray, rows: Optional[np.ndarray] = None) -> float:
    """The error of residuals (wirings x entries) over `rows` (all where None): each wiring's root of its sum of
    squares, averaged over the wirings (T's reading: the mean of the per-wiring stage errors)."""
    R = np.atleast_2d(np.asarray(R, dtype=float))
    if rows is not None:
        R = R[:, np.asarray(rows, dtype=bool)]
    return float(np.mean(np.sqrt(np.sum(R ** 2, axis=1))))


def choose_arm(R: Mapping[str, np.ndarray], base: str, rows: Optional[np.ndarray] = None) -> Tuple[str, float]:
    """The arm that lowers the error over `rows` most below the base's, and its fall; the base and 0 if none does (pure;
    ties to the first arm by name)."""
    e0 = err_of(R[base], rows)
    best = (base, 0.0)
    for arm in sorted(a for a in R if a != base):
        fall = e0 - err_of(R[arm], rows)
        if fall > best[1]:
            best = (arm, float(fall))
    return best


def fold_rows(odors_of: Sequence[Tuple[str, ...]], fold: Sequence[str]) -> np.ndarray:
    """The entries that belong to a fold's odors (any of them)."""
    f = set(fold)
    return np.array([bool(set(o) & f) for o in odors_of], dtype=bool)


def folds_by_choice(Ra: Mapping[str, np.ndarray], Rb: Mapping[str, np.ndarray], odors_of: Sequence[Tuple[str, ...]],
                    folds: Sequence[Sequence[str]], base: str = LINEAR) -> dict:
    """'Holds on odors left out', a context's arms as one choice (pure on the residuals; `Ra` against half a, `Rb`
    against half b, arm -> wirings x entries): for each fold the arm that lowers the error most on the other folds'
    odors' entries against half a (the base if none does; the fold's own entries never enter), its fall read on the
    fold's entries against half b; the falls pooled over the folds (each fold's entries the residuals of its own choice)
    against what the arm chosen on all odors against half a gives on the same entries against half b. 'holds' when the
    pooled fall is at least half of it (None where no arm falls on all odors)."""
    n = len(odors_of)
    chosen_all, fall_all_a = choose_arm(Ra, base, np.ones(n, dtype=bool))
    pooled = np.array(Rb[base], dtype=float, copy=True)
    held = np.zeros(n, dtype=bool)
    per = []
    for k, fo in enumerate(folds):
        out_k = fold_rows(odors_of, fo)
        arm, fall_a = choose_arm(Ra, base, ~out_k)
        pooled[:, out_k] = Rb[arm][:, out_k]
        held |= out_k
        per.append(dict(fold=k, odors=list(fo), chosen=arm, fall_other_folds_a=fall_a,
                        fall_fold_b=err_of(Rb[base], out_k) - err_of(Rb[arm], out_k)))
    l0, lf, l1 = err_of(Rb[base], held), err_of(pooled, held), err_of(Rb[chosen_all], held)
    fall_folds, fall_all = l0 - lf, l0 - l1
    keep = fall_folds / fall_all if fall_all > 0 else float('nan')
    holds = None if chosen_all == base or not fall_all > 0 else bool(keep >= 0.5)
    return dict(chosen_all=chosen_all, fall_all_a=fall_all_a, folds=per, loss0_b=l0, loss_folds_b=lf,
                loss_chosen_b=l1, fall_folds_b=fall_folds, fall_chosen_b=fall_all, keep_share=keep, holds=holds)


def grid_chance(Ra: Mapping[str, np.ndarray], Ra_perm: Sequence[Mapping[str, np.ndarray]], base: str = LINEAR,
                need: int = 19) -> dict:
    """'Beyond the chance of the grid' (pure on the residuals): the arm chosen against the recorded half a (the largest
    fall on all odors; the base and 0 if none) and the same choice against each odor-permuted half a, each on its own
    flies; beyond when the recorded fall exceeds the permuted one in at least `need` of them (None where no arm
    falls)."""
    arm, fall = choose_arm(Ra, base)
    perm = [choose_arm(Rp, base) for Rp in Ra_perm]
    n_below = int(sum(fall > f for _, f in perm))
    return dict(chosen=arm, fall=fall, perm_chosen=[a for a, _ in perm], perm_falls=[f for _, f in perm],
                n_permutations=len(perm), n_below=n_below,
                beyond=None if arm == base else bool(n_below >= need))


def context_choice(context: str, arms: Sequence[str], log=print) -> Optional[dict]:
    """A context's folds by choice and chance of the grid on T, from its arms' and its base's entries (E184's frames:
    half a with E136's 20 permuted references, half b); None while an entry is missing."""
    E184 = M._e184()
    Ea, Eb = E184.base_frame('fit'), E184.base_frame('held')
    if not Ea.frame.index.equals(Eb.frame.index):
        raise RuntimeError("E184's two frames do not hold the same entries")
    if len(Ea.perm_means) < M._e136().N_PERMS:
        raise RuntimeError(f"E184's half-a frame holds {len(Ea.perm_means)} permuted references")
    vals_a, vals_b = {}, {}
    for arm in (LINEAR,) + tuple(arms):
        va = [entry_values(context, arm, w, 'fit') for w in T_WIRINGS]
        vb = [entry_values(context, arm, w, 'held') for w in T_WIRINGS]
        if any(v is None for v in va + vb):
            return None
        vals_a[arm], vals_b[arm] = va, vb
    Ra = {a: residual_matrix(v, Ea) for a, v in vals_a.items()}
    Rb = {a: residual_matrix(v, Eb) for a, v in vals_b.items()}
    Rp = [{a: residual_matrix(v, Ea, mean=Ea.perm_means[i]) for a, v in vals_a.items()}
          for i in sorted(Ea.perm_means)]
    lock = require_lock(check_git=False)
    fc = folds_by_choice(Ra, Rb, Ea.odors_of(), lock['folds'])
    gc_ = grid_chance(Ra, Rp)
    log(f'E191 score: {context} folds chosen {[f["chosen"] for f in fc["folds"]]} (all odors {fc["chosen_all"]}), '
        f'keep {fc["keep_share"]:.3g}; grid {gc_["n_below"]} of {gc_["n_permutations"]}')
    return dict(context=context, folds=fc, grid=gc_)


def change_record(vals: Mapping, name: str, base: str, reading: str) -> dict:
    """a2's `change_class` (E189's `fall_class` with 'beyond' and 'within') of `name` against `base` at a reading."""
    return _a2().change_class(vals, name, base, reading)


def stage_changes(vals: Mapping, name: str, base: str, reading: str = 'T_b') -> Optional[Dict[str, float]]:
    """Each megamat stage's change (the mean over the reading's wirings of the arm's error minus the base's), None while a
    wiring is missing (pure)."""
    v, b = (vals.get(reading) or {}).get(name), (vals.get(reading) or {}).get(base)
    if not v or not b or set(b) - set(v):
        return None
    return {s: float(np.mean([float(v[w][s]) - float(b[w][s]) for w in b])) for s in M.STAGE_BARS
            if all(s in v[w] and s in b[w] for w in b)}


def difference_record(vals: Mapping, name: str, base: str, other: str, other_base: str, reading: str) -> dict:
    """E187's class with the map in the gain's place (pure): per wiring the arm's change in its context minus the same
    arm's change under one APL, its mean and standard error (SD over sqrt(n)), 'beyond' past the bar and twice the
    standard error."""
    v = vals.get(reading) or {}
    if any(n not in v for n in (name, base, other, other_base)):
        return dict(diff=None, se=None, beyond=None)
    ws = [w for w in v[base] if w in v[name] and w in v[other] and w in v[other_base]]
    if len(ws) < len(v[base]):
        return dict(diff=None, se=None, beyond=None)
    d = [(float(v[name][w]['stage']) - float(v[base][w]['stage']))
         - (float(v[other][w]['stage']) - float(v[other_base][w]['stage'])) for w in ws]
    m = float(np.mean(d))
    se = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else 0.0
    return dict(diff=m, se=se, beyond=bool(abs(m) > BAR and abs(m) > SE_TIMES * se), diffs=dict(zip(ws, d)))


def arm_classes(vals: Mapping, context: str, arm: str, at_bound: bool = False) -> dict:
    """An arm's classes from the megamat values (pure): its change from its context's base on T against half b and half
    a; 'does nothing', 'moves megamat' ('falls' / 'rises'), 'at a stage's cost', 'below the family' (a local context),
    'a compartment changes what the map does' (a local context of the family: the arm's change against the same arm's
    under one APL, with 'toward' the flies where it is lower), 'adds to the fitted model' (at A1). A hold at a bound
    gives no class."""
    F0 = M._e136()
    name, base = name_of(context, arm), name_of(context, LINEAR)
    tb, ta = change_record(vals, name, base, 'T_b'), change_record(vals, name, base, 'T_a')
    out = dict(context=context, arm=arm, map=parse_arm(arm)[0], site=parse_arm(arm)[1], change_T_b=tb['change'],
               se_T_b=tb['se'], change_T_a=ta['change'], se_T_a=ta['se'], at_bound=bool(at_bound))
    sc = stage_changes(vals, name, base)
    out.update({f'stage_change_{k}': v for k, v in (sc or {}).items()})
    if tb['change'] is None or ta['change'] is None or at_bound:
        out.update(does_nothing=None, moves=None, falls=None, rises=None, at_cost=None)
        return out
    moves = bool(tb['beyond'] and ta['beyond'] and np.sign(tb['change']) == np.sign(ta['change']))
    falls, rises = bool(moves and tb['change'] < 0), bool(moves and tb['change'] > 0)
    cost = None if sc is None else bool(falls and any(v > M.STAGE_BARS[k] for k, v in sc.items()))
    out.update(does_nothing=bool(tb['within'] and ta['within']), moves=moves, falls=falls, rises=rises, at_cost=cost,
               adds_fitted=bool(falls) if context == FITTED else None)
    if context in LOCAL and CONTEXT_START[context] == 'F':
        fb = M._e189().fall_class((vals.get('T_b') or {}).get(name) or {}, (vals.get('T_b') or {}).get(F0.FAMILY) or {})
        fa = M._e189().fall_class((vals.get('T_a') or {}).get(name) or {}, (vals.get('T_a') or {}).get(F0.FAMILY) or {})
        out['below_family'] = None if fb['confirmed'] is None or fa['confirmed'] is None else \
            bool(fb['confirmed'] and fa['confirmed'])
        db = difference_record(vals, name, base, name_of(ONE, arm), F0.FAMILY, 'T_b')
        da = difference_record(vals, name, base, name_of(ONE, arm), F0.FAMILY, 'T_a')
        ch = None if db['beyond'] is None or da['beyond'] is None else bool(
            db['beyond'] and da['beyond'] and np.sign(db['diff']) == np.sign(da['diff']))
        out.update(compartment_diff_T_b=db['diff'], compartment_se_T_b=db['se'], compartment_diff_T_a=da['diff'],
                   compartment_changes=ch, compartment_toward=None if not ch else bool(db['diff'] < 0))
    return out


def suppression_spread(r_on: pd.Series, r_off: pd.Series, floor: float = 0.5 / 1732) -> float:
    """E35's spread of the suppression across odors (pure): the SD over the APL16 odors of log(the response fraction with
    APL off over that with APL on, the latter floored at half a KC of 1732)."""
    on = r_on.reindex(H.APL16_ODORS).astype(float)
    off = r_off.reindex(H.APL16_ODORS).astype(float)
    return float(np.log(off / on.clip(lower=floor)).std(ddof=1))


def flies_suppression_spread() -> float:
    """The flies' spread of the suppression (E35's measure on kcq.apl_effect's per-odor response fractions, control
    flies over APL output blocked (TNT), baseline-noise units)."""
    from kcq import apl_effect as A
    return suppression_spread(A.frac_data('on', 'noise'), A.frac_data('off', 'noise'))


STEEP_CLAW_ARMS: Tuple[str, ...] = ('P2-cb', 'P4-c', 'P4-cb', 'H-c')
EQUAL_CONTEXTS: Tuple[str, ...] = ('ZH2', 'ZR3', 'ZQ4')


def outcome_letters(identity_failed: bool, option_failed: bool, arms: Sequence[Mapping],
                    contexts: Sequence[Mapping] = (), apl16: Sequence[Mapping] = ()) -> dict:
    """The outcome (pure on the score's rows): the first of (z), (a), (b), (c), (d) that applies (None while an arm that
    falls without a stage's cost has a class still unread), and the letters beside: (y), (e) with 'toward' and
    'specific', (f), (g), (h) with 'inside every band', (i), (j), (k), (l). `arms` the arms' class rows, `contexts` the
    contexts' choice rows (context, beyond, holds, fall), `apl16` wave A's rows (arm, evens, bands_kept)."""
    def any_(key, rows=arms):
        return any(r.get(key) is True for r in rows)
    read = [r for r in arms if r.get('moves') is not None]
    fails_later = [r for r in arms if r.get('falls') and r.get('at_cost') is False and any(
        r.get(k) is False for k in ('holds_odors', 'beyond_chance', 'passes_guard', 'holds_panels'))]
    clean_falls = [r for r in arms if r.get('falls') and r.get('at_cost') is False]
    first = None
    if identity_failed:
        first = 'z'
    elif any_('improves_and_holds'):
        first = 'a'
    elif fails_later:
        first = 'b'
    elif any_('moves', read) and not clean_falls:
        first = 'c'
    elif read and not any_('moves', read):
        first = 'd'
    beside = []
    if option_failed:
        beside.append('y')
    if any_('compartment_changes'):
        beside.append('e')
    eq = [r for r in arms if r.get('context') in EQUAL_CONTEXTS and r.get('compartment_changes') is not None]
    if eq and not any_('compartment_changes', eq):
        beside.append('f')
    if any_('stands_in'):
        beside.append('g')
    steep = [r for r in apl16 if r.get('arm') in STEEP_CLAW_ARMS]
    if any_('evens', steep):
        beside.append('h')
    by = {(r.get('context'), r.get('map'), r.get('site')): r for r in arms}
    for (ctx, m, s), r in by.items():
        o = by.get((ctx, m, 'b' if s == 'c' else 'c' if s == 'b' else None))
        if s in ('c', 'b') and o and r.get('falls') and o.get('rises'):
            beside.append('i')
            break
    if any_('at_bound'):
        beside.append('j')
    falling = [c for c in contexts if c.get('fall') and c['fall'] > 0]
    if falling:
        top = max(falling, key=lambda c: c['fall'])
        if top.get('beyond') is False:
            beside.append('k')
    if any_('adds_fitted'):
        beside.append('l')
    return dict(first=first, beside=beside,
                e_toward=any_('compartment_toward'), e_specific=any_('specific_to_place'),
                h_inside_bands=any(r.get('evens') and r.get('bands_kept') for r in steep) if steep else None)


def improves_and_holds(r: Mapping) -> Optional[bool]:
    """'Improves and holds' (pure): falls, not at a stage's cost, holds on odors left out, beyond the chance of the grid,
    passes the guard, holds on the panels and, in a local context, is below the family; None while one is unread."""
    keys = ['falls', 'holds_odors', 'beyond_chance', 'passes_guard', 'holds_panels']
    if r.get('context') in LOCAL:
        keys.append('below_family')
    if r.get('falls') is False or r.get('at_cost') is True:
        return False
    vals = [r.get(k) for k in keys] + [None if r.get('at_cost') is None else not r['at_cost']]
    if any(v is False for v in vals):
        return False
    return True if all(v is True for v in vals) else None


def bouton_share(run, wiring: str) -> Optional[float]:
    """The share of APL's inhibition of the claws' drive made at the boutons (E94's `claw_loss_shares` on a saved run's
    window means), None if it cannot be read."""
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E94_bouton_share as E94
    try:
        W = E83.wiring_parts(wiring)['W']
        on, off = run.conditions['on'], run.conditions['off']
        b_off = off['bouton_win'].reindex(index=W.columns)
        b_on = on['bouton_win'].reindex(index=W.columns, columns=b_off.columns)
        c_on = on['claw_win'].reindex(index=W.index, columns=b_off.columns)
        return float(E94.claw_loss_shares(W.to_numpy(dtype=float), b_off.to_numpy(dtype=float),
                                          b_on.to_numpy(dtype=float), c_on.to_numpy(dtype=float))['bouton_share'])
    except Exception:      # a reading beside; the score names what it could not read
        return None


def one_pattern_shares(context: str, arm: str, wiring: str, ref: Optional[float]) -> Optional[dict]:
    """The share of a local read's APL map that is one pattern (E162's `apl_map_shared`, APL on, the response window),
    on the potential and on the mapped output at the read's reference; None under one APL or while not saved."""
    if CONTEXT_KIND[context] == 'one':
        return None
    pot = _saved_potentials_of(read_tag(context, arm, PANEL, wiring), read_dirs()) if arm != LINEAR else \
        base_potentials(context, wiring)
    if pot is None:
        return None
    c, w = (pot.index.get_level_values(i) for i in (0, 1))
    win = pot[(c == 'on') & (w == 'win')].droplevel([0, 1])
    E162 = M._e162()
    out = dict(potential=E162.apl_map_shared(win)['shared'])
    m = parse_arm(arm)[0] if arm != LINEAR else LINEAR
    if m in ALL_CURVES and ref:
        out['mapped'] = E162.apl_map_shared(pd.DataFrame(map_potentials(m, win.to_numpy(dtype=float), ref),
                                                         index=win.index, columns=win.columns))['shared']
    return out


PANEL_HOLD_BARS: Dict[Tuple[str, str, str], float] = {
    ('validation2', 'validation2', 'on'): M.PANEL_BARS['validation2'],
    ('mixtures', 'cmix', 'on'): M.PANEL_BARS['mixtures (control)'],
    ('apl16', 'apl16', 'on'): M.PANEL_BARS['apl16 somata, APL on'],
    ('apl16', 'apl16', 'off'): M.PANEL_BARS['apl16 somata, APL off'],
}


def panels_hold(arm_v: Mapping[Tuple[str, str, str], Mapping[str, float]],
                base_v: Mapping[Tuple[str, str, str], Mapping[str, float]], flags: Sequence[str]) -> dict:
    """'Holds on the panels' (pure on E136's `panel_values`): on every held-out panel the mean over the wirings read of
    the arm's KC-soma error minus the family's on the same wirings no worse than the panel's bar, and no APL16 read
    with a realism flag; None while a panel is not read."""
    out, worse = {}, False
    for key, bar in PANEL_HOLD_BARS.items():
        a, b = arm_v.get(key) or {}, base_v.get(key) or {}
        ws = [w for w in a if w in b]
        if not ws:
            return dict(holds=None, why=f'{key} not read', changes=out)
        ch = float(np.mean([a[w] - b[w] for w in ws]))
        out['/'.join(key)] = ch
        worse |= ch > bar
    bands = not any(str(f) for f in flags)
    return dict(holds=bool(not worse and bands), bands_kept=bands, changes=out)


def place_classes(vals: Mapping, rows: Sequence[dict], frozen: Sequence[Tuple[str, str]]) -> List[dict]:
    """The gated classes of place and coupling, on the arm rows in place (pure on the values): 'specific to place' (the
    arm in a compartment context falls further than in each of the three random partitions of that size, each against
    its own base, by more than the bar, on T against half b), 'a gain by place' (its frozen curve keeps at least half of
    its change), 'holds with coupled units' (an arm of L0 keeps at least half of its change in L1). Returns a record per
    arm so read."""
    out = []

    def ch(ctx, arm):
        return change_record(vals, name_of(ctx, arm), name_of(ctx, LINEAR), 'T_b')['change']
    by = {(r['context'], r['arm']): r for r in rows}
    for (ctx, arm), r in by.items():
        rec = {}
        if ctx in Z_READ:
            mine = ch(ctx, arm)
            n = {'ZH2': 2, 'ZR3': 3, 'ZQ4': 4, 'ZC12': 12, 'ZK64': 64}[ctx]
            rnd = [ch(f'ZD{n}r{d}', arm) if (f'ZD{n}r{d}', arm) in by else None for d in range(1, M.Z_RANDOM_DRAWS + 1)]
            if mine is not None and all(x is not None for x in rnd):
                r['specific_to_place'] = bool(all(mine < x - BAR for x in rnd))
                rec.update(random=rnd, specific=r['specific_to_place'])
            fz = arm_name(FROZEN + r['map'], r['site']) if r['map'] in CURVES else None
            if fz and (ctx, fz) in frozen:
                f = ch(ctx, fz)
                if f is not None and mine:
                    r['gain_by_place'] = bool(f / mine >= 0.5)
                    rec.update(frozen=f, gain_by_place=r['gain_by_place'])
            if rec:
                rec.update(context=ctx, arm=arm, change=mine)
        if ctx == 'L0' and (COUPLED, arm) in by:
            mine, c1 = ch('L0', arm), ch(COUPLED, arm)
            if mine and c1 is not None:
                r['holds_coupled'] = bool(c1 / mine >= 0.5)
                rec.update(context=ctx, arm=arm, change=mine, coupled=c1, holds_coupled=r['holds_coupled'])
        if rec:
            out.append(rec)
    return out


def part_score(log=print, with_choices: bool = True) -> dict:
    """The score (no simulation): every listed megamat arm's classes against its context's base on T (both halves),
    with the readings beside (each stage's change, the hold's factor on APL, the share of APL's inhibition at the
    boutons, the co-response, the one-pattern share on the potential and the mapped output, E98's ratios through the
    arm's map from step 0); each context's folds by choice and chance of the grid; E139's class on the eight wirings for
    an arm read on S (gate 'other_wirings'); wave A's APL16 rows (the APL-effect statistics, the bands, E35's spread of
    the suppression against the family's); the outcome letters. Writes score.json, score_arms.csv, score_contexts.csv
    and score_apl16.csv."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    F0 = M._e136()
    rl = read_list()
    rt = reads_table()
    rti = rt.set_index('tag') if len(rt) else pd.DataFrame()
    mega = rl[(rl['panel'] == PANEL) & (rl['arm'] != LINEAR)]
    pairs = sorted({(str(r['context']), str(r['arm'])) for r in mega.to_dict('records')
                    if not is_frozen(str(r['arm']))})
    frozen = sorted({(str(r['context']), str(r['arm'])) for r in mega.to_dict('records') if is_frozen(str(r['arm']))})
    ctxs = sorted({c for c, _ in pairs} | ({ONE} if pairs else set()))
    loaders = {name_of(c, a): loader_of(c, a) for c, a in pairs + frozen}
    loaders.update({name_of(c, LINEAR): loader_of(c, LINEAR) for c in ctxs if c != ONE})
    sc = score_names(loaders, ('T_b', 'T_a'))
    step0 = _read_json(out_dir() / 'step0.json')
    ratios = {}
    for r in step0.get('flies_apl') or []:
        ratios.setdefault(r['map'], {})[r['comparison']] = (r['ratio_min'], r['ratio_max'])
    rows = []
    for c, a in pairs:
        tags = [read_tag(c, a, PANEL, w) for w in T_WIRINGS]
        got = [rti.loc[t] for t in tags if len(rti) and t in rti.index]
        at_bound = any(str(g.get('at_bound_apl')).lower() == 'true' or str(g.get('at_bound_thr')).lower() == 'true'
                       for g in got)
        r = arm_classes(sc['vals'], c, a, at_bound)
        r.update(n_read=len(got), apl_factor=float(np.mean([float(g['apl_factor']) for g in got])) if got else None,
                 co_error=float(np.mean([float(g['co_error']) for g in got if 'co_error' in g and pd.notna(g['co_error'])]))
                 if got and all('co_error' in g for g in got) else None,
                 level_T_b=(sc['level'].get('T_b') or {}).get(name_of(c, a), {}).get('stage'),
                 v1_range=(ratios.get(parse_arm(a)[0]) or {}).get('V1'), v2_range=(ratios.get(parse_arm(a)[0]) or {}).get('V2'))
        shares, pats = [], []
        for w in T_WIRINGS:
            run = load_run(read_tag(c, a, PANEL, w))
            if run is not None:
                shares.append(bouton_share(run, w))
                pats.append(one_pattern_shares(c, a, w, (run.info or {}).get('reference')))
        ok = [x for x in shares if x is not None]
        r['bouton_share'] = float(np.mean(ok)) if ok else None
        pp = [x for x in pats if x]
        r['one_pattern_potential'] = float(np.mean([x['potential'] for x in pp])) if pp else None
        r['one_pattern_mapped'] = float(np.mean([x['mapped'] for x in pp if 'mapped' in x])) \
            if any('mapped' in x for x in pp) else None
        rows.append(r)
    ctx_rows = []
    if with_choices:
        for c in ctxs:
            arms = [a for cc, a in pairs if cc == c]
            if not arms:
                continue
            ch = context_choice(c, arms, log)
            if ch is None:
                ctx_rows.append(dict(context=c, arms=len(arms), complete=False))
                continue
            ctx_rows.append(dict(context=c, arms=len(arms), complete=True, chosen=ch['grid']['chosen'],
                                 fall=ch['grid']['fall'], beyond=ch['grid']['beyond'], n_below=ch['grid']['n_below'],
                                 holds=ch['folds']['holds'], keep_share=ch['folds']['keep_share'],
                                 chosen_all=ch['folds']['chosen_all'], folds=ch['folds']['folds']))
            for r in rows:
                if r['context'] == c:
                    mine = r['arm'] == ch['folds']['chosen_all']
                    r['holds_odors'] = ch['folds']['holds'] if mine else None
                    r['beyond_chance'] = ch['grid']['beyond'] if r['arm'] == ch['grid']['chosen'] else None
    place_rows = place_classes(sc['vals'], rows, frozen)
    # E139's class on the eight wirings, for arms read on S (gate 'other_wirings')
    s_done = {(str(x['context']), str(x['arm'])) for x in rl.to_dict('records') if str(x['wiring']) in S_WIRINGS}
    if s_done:
        with registered(loaders) as F:
            for r in rows:
                if (r['context'], r['arm']) in s_done:
                    g = _a2().class_on(F, name_of(r['context'], r['arm']), list(ALL_WIRINGS))
                    r['passes_guard'] = g.get('improves')
                    r['e139_class'] = g.get('cls')
    # wave A
    apl_rows = []
    a_arms = sorted({str(x['arm']) for x in rl.to_dict('records') if str(x['panel']) == APL16})
    if a_arms:
        flies = flies_suppression_spread()
        fam = {}
        with registered({name_of(ONE, a): loader_of(ONE, a) for a in a_arms}) as F:
            for a in a_arms:
                ar = F.apl16_rows(name_of(ONE, a))
                for _, x in ar.iterrows():
                    w = x['wiring']
                    run, b = load_run(read_tag(ONE, a, APL16, w)), base_run(ONE, w, APL16)
                    sp = sp0 = None
                    if run is not None and b is not None:
                        on_a =H.abbrev_columns(run.conditions['on']['responses'].astype(float) > 0.5).mean()
                        off_a = H.abbrev_columns(run.conditions['off']['responses'].astype(float) > 0.5).mean()
                        on_b = H.abbrev_columns(b.conditions['on']['responses'].astype(float) > 0.5).mean()
                        off_b = H.abbrev_columns(b.conditions['off']['responses'].astype(float) > 0.5).mean()
                        sp, sp0 = suppression_spread(on_a, off_a), suppression_spread(on_b, off_b)
                    apl_rows.append(dict(arm=a, **{k: v for k, v in x.items() if k != 'arm'},
                                         suppression_spread=sp, family_suppression_spread=sp0,
                                         flies_suppression_spread=flies))
        ad = pd.DataFrame(apl_rows, columns=sorted({k for x in apl_rows for k in x} | {'arm', 'realism_flag'}))
        for a in a_arms:
            sub = ad[ad['arm'] == a]
            ev = (sub['suppression_spread'] < sub['family_suppression_spread']).sum() if len(sub) else 0
            flags = sub['realism_flag'].fillna('').astype(str) if 'realism_flag' in sub else pd.Series(dtype=str)
            fam[a] = dict(arm=a, n=len(sub), evens=bool(len(sub) == len(T_WIRINGS) and ev >= 3) if len(sub) else None,
                          bands_kept=bool(len(sub) and (flags == '').all()) if len(sub) else None,
                          flags=sorted(set(flags) - {''}))
        apl_summary = list(fam.values())
    else:
        apl_summary = []
    # confirmation: the held-out panels under one APL (gate 'confirmation')
    conf = {str(x['arm']) for x in rl.to_dict('records') if str(x.get('gate', '')) == 'confirmation'
            and str(x['context']) == ONE}
    if conf:
        with registered({name_of(ONE, a): loader_of(ONE, a) for a in conf}) as F:
            pb = F.panel_values(F.score_panels(F0.FAMILY, wirings=list(T_WIRINGS)), F0.FAMILY)
            for a in conf:
                n = name_of(ONE, a)
                pa = F.panel_values(F.score_panels(n, wirings=list(T_WIRINGS)), n)
                ar = F.apl16_rows(n)
                flags = list(ar['realism_flag'].fillna('').astype(str)) if 'realism_flag' in ar else []
                ph = panels_hold(pa, pb, flags)
                for r in rows:
                    if r['context'] == ONE and r['arm'] == a:
                        r.update(holds_panels=ph['holds'], panel_changes=ph['changes'])
    # stands in for the breadth weighting (E183's stands_in_of, for an arm in K0)
    k0 = [r for r in rows if r['context'] == K0 and r.get('moves') is not None]
    if k0:
        with registered(loaders) as F:
            co = M._e189().coresponse_on_t(F, [F0.FAMILY] + [name_of(K0, r['arm']) for r in k0])
        for r in k0:
            n = name_of(K0, r['arm'])
            cm, cf = (sc['common'].get('T_b') or {}).get(n), (sc['common'].get('T_b') or {}).get(F0.FAMILY)
            if cm and cf and n in co and F0.FAMILY in co:
                r['stands_in'] = M._e183().stands_in_of(cm, cf, co[n], co[F0.FAMILY])['stands_in']
    for r in rows:
        r['improves_and_holds'] = improves_and_holds(r)
    # one number fitted: the value chosen on S against half a, read on T against half b (gate 'one_number_fitted')
    one = []
    on_rows = [x for x in rl.to_dict('records') if str(x.get('gate', '')) == 'one_number_fitted' and x['arm'] != LINEAR]
    srcs = sorted({(str(x['context']), parse_arm(str(x['arm']))[1]) for x in on_rows})
    for c, site in srcs:
        cands = [a for _, a in pairs if _ == c and parse_arm(a)[1] == site and
                 (parse_arm(a)[0] in ONE_NUMBER_MAPS or any(parse_arm(a)[0] in v for v in ONE_NUMBER_MAPS.values()))]
        sa = score_names({name_of(c, a): loader_of(c, a) for a in cands}
                         | {name_of(c, LINEAR): loader_of(c, LINEAR)}, ('S_a',))
        lv = {a: (sa['level'].get('S_a') or {}).get(name_of(c, a), {}).get('stage') for a in cands}
        got = {a: v for a, v in lv.items() if v is not None}
        if not got:
            continue
        pick = min(got, key=got.get)
        tb = change_record(sc['vals'], name_of(c, pick), name_of(c, LINEAR), 'T_b')
        one.append(dict(context=c, site=site, S_a=lv, chosen=pick, change_T_b=tb['change'], se_T_b=tb['se'],
                        falls_T_b=tb['confirmed']))
    id_failed = identity_state(lock) == 'failed'
    opt_failed = identity_state(lock, OPTION_IDENTITIES) == 'failed'
    letters = outcome_letters(id_failed, opt_failed, rows, ctx_rows, apl_summary)
    _write_csv(pd.DataFrame(rows), 'score_arms.csv')
    _write_csv(pd.DataFrame([{k: v for k, v in c.items() if k != 'folds'} for c in ctx_rows]), 'score_contexts.csv')
    if apl_rows:
        _write_csv(pd.DataFrame(apl_rows), 'score_apl16.csv')
    rec = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], letters=letters, n_arms=len(rows),
               n_read_on_T=sum(r['moves'] is not None for r in rows), contexts=ctx_rows, apl16=apl_summary,
               one_number=one, place=place_rows,
               identity=identity_state(lock), option_identities=identity_state(lock, OPTION_IDENTITIES),
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / 'score.json', rec)
    log(f"E191 score: {len(rows)} arms, {rec['n_read_on_T']} read on T; outcome {letters['first']} "
        f"(beside {letters['beside']}), {rec['seconds']:.0f} s")
    return rec


VARIANT_READ_COLUMNS: Tuple[str, ...] = M.VARIANT_READ_COLUMNS


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its listed read (wave, context, arm, map, site, panel, wiring), the map's olfsysm
    settings and reference, the hold, the start run, and VARIANT_READ_COLUMNS from the tag's row of the reads. A run
    with no row in the reads is refused (no simulation)."""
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
        context, arm, panel, wiring = parse_tag(tag)
        m, s = parse_arm(arm)
        form = d.get('form') or {}
        r = dict(tag=tag, variant=tag, context=context, start=CONTEXT_START[context], arm=arm, map=m, site=s,
                 panel=panel, wiring=wiring, wave=lr['wave'], hold_form=d.get('hold_form'),
                 apl_bracket=json.dumps(d.get('apl_bracket')), start_run=d.get('start_run'), subdir='read',
                 model=d.get('model'), reading=d.get('reading', 'read'), reference=d.get('reference'),
                 apl_inh_divisive=form.get('apl_inh_divisive'), bouton_inh_divisive=form.get('bouton_inh_divisive'),
                 **{k: form.get(k) for k in ('apl_curve_claws', 'apl_curve_boutons', 'apl_curve_ref', 'apl_curve_n',
                                             'apl_curve_ceiling', 'apl_curve_thr')})
        r['kind_words'] = (f"{arm} ({MAP_WORDS.get(m, m)}, {SITE_WORDS.get(s, s)}) in {CONTEXT_WORDS[context]}; on the "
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
# the gated reads (amendment b) and the amendment

B_ID = 'b'
B_KEY = f'{M.AMENDMENT_PREFIX}{B_ID}'
GATES_FILE = 'gates.json'
GATE_ORDER: Tuple[str, ...] = ('other_wirings', 'place', 'coupled_units', 'fitted_model_in_compartments',
                               'release_threshold', 'one_number_fitted', 'confirmation')
GATE_RULES: Dict[str, str] = {
    'other_wirings': ("opened by the arms that fall on T against both halves (not at a bound), at most four, the "
                      "largest falls on T against half b first: each arm on S's four wirings, with its context's base "
                      "on a wiring of S where none is saved (ZC12's three; E191 reads them)"),
    'place': ("opened by the arms in a compartment context whose change differs from the same arm's under one APL "
              "('a compartment changes what the map does'), at most two, the largest differences on T against half b "
              "first: the arm in the three random partitions of its partition's size (a2's ZD<n>r1 to r3) on T, with "
              "their bases where E190 has none; a curve's frozen version (FZ<map>-<site>: its own read's curve averaged "
              "over odors as a gain by compartment under linear APL, at its sites) on T; an arm in ZH2 also in ZH1"),
    'coupled_units': ("opened by the arms that move megamat in L0, at most three, the largest changes first: the arm "
                      "in L1 on T (E162's U1 its base)"),
    'fitted_model_in_compartments': ("opened by the arms that fall at the fitted model under one APL or fall in a "
                                     "context at the family, at most three (the largest falls first; an arm by its map "
                                     "and site): the bases and the arms in A1ZQ4, A1ZK64 and A1L0 on T"),
    'release_threshold': ("opened by a P arm (P2, P4) that moves megamat: at the one that moved it most (the largest "
                          "change on T against half b in size), T67 (n 1, threshold 0.67 of the reference) at its site "
                          "in its context on T"),
    'one_number_fitted': ("opened by the arms that fall and also hold on odors left out, at most two (not the gain, "
                          "which has no number): the three more values of its number (P: n 1.5, 3, 6; S: ceilings 4/3, "
                          "4, 8; H: ceilings 1.5, 3, 4) at its site in its context on the eight wirings, with the "
                          "context's bases on S where none is saved; the value chosen on S against half a, read on T "
                          "against half b (the score)"),
    'confirmation': ("opened by the arms that pass every class before it (falls, not at a stage's cost, holds on odors "
                     "left out, beyond the chance of the grid, passes the guard, below the family in a local context), "
                     "at most two: under one APL the arm on validation2, the mixtures and the APL16 input on T (the "
                     "reference the family's run on that panel over megamat's odors in it, or all its odors where it "
                     "has none); in a local context, and E98's stimuli on the hemibrain wiring, the read path is "
                     "written when the gate opens (refused until then)"),
}
SCORE_CHOICES: Tuple[str, ...] = (
    "An arm's change is from its context's base on the same wirings and flies, the mean over T of the per-wiring "
    "stage errors (E189's reading_scores); 'moves' needs both halves beyond the bar and twice the standard error, in "
    "one direction (a2's change_class).",
    "'At a stage's cost' reads each stage's change on T against half b against E190's stage bars (the PN dendrites' "
    "0.045 beside the entry's three; APL acts after them, so theirs does not move).",
    "The folds by choice and the chance of the grid read every wiring's own weighted residuals (E184's residuals of its "
    "strength entries against the half's references, as its stage error) and take the mean over T of each wiring's "
    "root of the sum of squares over the entries in question; an entry belongs to a fold when one of its odors is the "
    "fold's. A context's choice is among the arms read there; 'holds on odors left out' and 'beyond the chance of the "
    "grid' are the context's, and an arm carries them only where it is the arm chosen on all odors against half a "
    "(otherwise None, it is not the context's choice).",
    "E35's spread of the suppression across the APL16 odors (the SD of log(response fraction with APL off over APL on, "
    "the latter floored at half a KC of 1732)) for each wave A read beside the family's APL16 run on the wiring and the "
    "flies' (kcq.apl_effect's fractions in baseline-noise units); (h) 'evens' when it is below the family's on three "
    "or more of T's four wirings, 'inside every band' when no wave A read of the arm has a realism flag.",
    "The share of APL's inhibition at the boutons: E94's claw_loss_shares on each read's saved window means (the "
    "family's 0.71). The share of APL's inhibition in the first 150 ms is not read: the saved runs hold window means "
    "only, and no read records APL's inhibition by step.",
    "The one-pattern share: E162's apl_map_shared on the read's saved potentials (APL on, the response window), on the "
    "potential and on the curve's output at the read's reference (pyolfsysm's apl_curve on the window means).",
    "E98's two ratios for an arm are its map's through step 0's B1 traces (they are the family's at its APL16 fits; a "
    "context does not change them).",
)


def gates_path() -> Path:
    return out_dir() / GATES_FILE


def require_b(lock: Mapping) -> dict:
    am = lock.get(B_KEY)
    if not am:
        raise RuntimeError('amendment b is not in the lock (--part amend-b, then commit it)')
    return am


def amendment_b() -> dict:
    """Amendment b (piece B, before any gated read): the gated reads' curves, contexts and rules, the frozen curve, the
    reference on another panel, the score's choices, the olfsysm option's names and part I's four identities with the
    option."""
    lk190 = M.require_lock(check_git=False)
    a2 = (lk190.get(f'{M.AMENDMENT_PREFIX}{M.A2_ID}') or {}).get('contexts') or {}

    def num(v):
        return v if np.isfinite(v) else 'inf'
    return dict(
        id=B_ID, words="E191's piece B: the gated reads' rules and the score's choices, before any gated read",
        gated_curves={m: {k: num(v) for k, v in c.items()} for m, c in GATED_CURVES.items()},
        one_number_maps={k: list(v) for k, v in ONE_NUMBER_MAPS.items()},
        gated_contexts={c: dict(start=CONTEXT_START[c], kind=CONTEXT_KIND[c], words=CONTEXT_WORDS[c],
                                **({'partition': ZONE_OF[c], 'partition_sha256': a2[ZONE_OF[c]]['sha256']}
                                   if c in ZONE_OF else {}))
                        for c in GATED_CONTEXTS},
        frozen=("FZ<map>-<site>: the arm's curve in its own read in the compartment context, on the same wiring, as a "
                "gain by compartment under linear APL: ln of the mean over megamat's odors of the curve's output over "
                "the mean of the potential (APL on, the response window), within +-ln 4, through a2's zone_weights "
                "(APL->claw for c, APL->bouton for b)"),
        panel_reference=("on a panel other than megamat, the context's base on that panel over megamat's odors in it "
                         "(the APL16 input's twelve), or over all its odors where it has none"),
        gates={g: dict(rule=GATE_RULES[g], reads=GATES[g]['reads']) for g in GATE_ORDER},
        read_list=READ_LIST_GATED, score=list(SCORE_CHOICES),
        option=dict(names=['apl_curve_claws', 'apl_curve_boutons', 'apl_curve_ref', 'apl_curve_n', 'apl_curve_ceiling',
                           'apl_curve_thr'], detected="olfsysm.ModelParams().kc has apl_curve_claws and olfsysm has "
                                                      "apl_curve (option_built)",
                    readers=("kcq.apl_units' curve_of (olfsysm's apl_curve, bit for bit) in the units' reader and in "
                             "E191's one-APL reader (claw_inputs_curve)")),
        identities_with_option=dict(
            linF="the linear setting (both switches, the reference alone) under one APL on P3 against the family's "
                 "saved megamat run (E189's identity_b_record)",
            linL0="the linear setting in L0 on P3 against E162's U0 (E187's identity_record)",
            linZQ4="the linear setting in ZQ4 on P3 against E190's ZQ4-base (E187's identity_record)",
            curveL0=f"{CURVE_CHECK_ARM} at L0's reference on P3: the units' reading against olfsysm's own claws and "
                    f"potentials on two odors (claws_check)"),
    )


def write_amendment_b() -> dict:
    """Amendment b written over the committed lock (E190's `amended_lock`: every earlier entry byte for byte), to both
    copies with the same bytes; commit it before any gated read."""
    old_text = LOCK_COPY.read_text()
    rec = M.amended_lock(json.loads(old_text), amendment_b(), _sha256_file(LOCK_COPY))
    text = json.dumps(_js(rec), indent=1) + '\n'
    if not text.startswith(old_text.rstrip()[:-1].rstrip()):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def _top(rows: Sequence[Mapping], key, n: int) -> List[Mapping]:
    return sorted(rows, key=key)[:n]


def _base_rows(ctx: str, wirings: Sequence[str], panel: str = PANEL) -> List[dict]:
    """A context's base reads on `wirings` where no base is saved (E191 reads them)."""
    return [dict(_row(GATED, ctx, LINEAR, w, panel)) for w in wirings if base_run(ctx, w, panel) is None]


def gate_rows(arms: Sequence[Mapping], lock: Mapping) -> Dict[str, dict]:
    """The gated reads each gate lists from the score's arm rows (`GATE_RULES`; the base reads where none is saved,
    each listed once, by the first gate that needs it), with the arms that opened it; a gate whose reads would pass its
    budget lists its first rows only (its 'cut')."""
    out: Dict[str, dict] = {}
    listed: set = set()

    def add(gate, opened, rows):
        rows = [dict(r, gate=gate) for r in rows]
        uniq = []
        for r in rows:
            if r['tag'] not in listed:
                listed.add(r['tag'])
                uniq.append(r)
        cap = GATES[gate]['reads']
        out[gate] = dict(arms=[f"{a['context']}-{a['arm']}" for a in opened], rows=uniq[:cap],
                         cut=max(0, len(uniq) - cap))
    ok = [a for a in arms if not a.get('at_bound')]
    falls = [a for a in ok if a.get('falls')]
    by_fall = lambda a: float(a.get('change_T_b') or 0.0)     # noqa: E731
    op = _top(falls, by_fall, 4)
    add('other_wirings', op, [r for a in op for r in _base_rows(a['context'], S_WIRINGS)
                              + [_row(GATED, a['context'], a['arm'], w) for w in S_WIRINGS]])
    zs = [a for a in ok if a['context'] in Z_READ and a.get('compartment_changes')]
    op = _top(zs, lambda a: -abs(float(a.get('compartment_diff_T_b') or 0.0)), 2)
    rows = []
    for a in op:
        n = len(set(_a2().context_labels(a['context'], M.require_lock(check_git=False)).tolist()))
        for d in range(1, M.Z_RANDOM_DRAWS + 1):
            z = f'ZD{n}r{d}'
            rows += _base_rows(z, T_WIRINGS) + [_row(GATED, z, a['arm'], w) for w in T_WIRINGS]
        if parse_arm(a['arm'])[0] in CURVES:
            rows += [_row(GATED, a['context'], arm_name(FROZEN + parse_arm(a['arm'])[0], parse_arm(a['arm'])[1]), w)
                     for w in T_WIRINGS]
        if a['context'] == 'ZH2':
            rows += [_row(GATED, 'ZH1', a['arm'], w) for w in T_WIRINGS]
    add('place', op, rows)
    l0 = [a for a in ok if a['context'] == 'L0' and a.get('moves')]
    op = _top(l0, lambda a: -abs(float(a.get('change_T_b') or 0.0)), 3)
    add('coupled_units', op, [_row(GATED, COUPLED, a['arm'], w) for a in op for w in T_WIRINGS])
    fit = [a for a in falls if a['context'] == FITTED or a['context'] in CONTEXTS]
    best: Dict[str, Mapping] = {}
    for a in sorted(fit, key=by_fall):
        best.setdefault(a['arm'], a)
    op = list(best.values())[:3]
    add('fitted_model_in_compartments', op,
        ([r for c in A1_LOCAL for r in _base_rows(c, T_WIRINGS)] if op else [])
        + [_row(GATED, c, a['arm'], w) for a in op for c in A1_LOCAL for w in T_WIRINGS])
    ps = [a for a in ok if a['map'] in ('P2', 'P4') and a.get('moves')]
    op = _top(ps, lambda a: -abs(float(a.get('change_T_b') or 0.0)), 1)
    add('release_threshold', op, [_row(GATED, a['context'], arm_name('T67', a['site']), w) for a in op
                                  for w in T_WIRINGS])
    hold = [a for a in falls if a.get('holds_odors') and a['map'] in ONE_NUMBER_MAPS]
    op = _top(hold, by_fall, 2)
    add('one_number_fitted', op, [r for a in op for r in _base_rows(a['context'], ALL_WIRINGS)
                                  + [_row(GATED, a['context'], arm_name(v, a['site']), w)
                                     for v in ONE_NUMBER_MAPS[a['map']] for w in ALL_WIRINGS]])
    conf = [a for a in falls if a.get('at_cost') is False and all(a.get(k) is True for k in
                                                                  ('holds_odors', 'beyond_chance', 'passes_guard'))
            and (a['context'] not in LOCAL or a.get('below_family') is True)]
    op = _top(conf, by_fall, 2)
    local = [a for a in op if a['context'] != ONE]
    if local:
        raise NotImplementedError(f"confirmation of {[a['context'] + '-' + a['arm'] for a in local]}: a panel path in a "
                                  f"local context and E98's stimuli are written when the gate opens")
    add('confirmation', op, [_row(GATED, ONE, a['arm'], w, panel) for a in op
                             for panel in ('validation2', 'mixtures', APL16) for w in T_WIRINGS])
    return out


def part_gates(log=print) -> dict:
    """Lists the gated reads (no simulation) from the score's arm rows (score_arms.csv, `part_score` first), under a
    lock that holds amendment b: each gate's rows appended to read_list_gated.csv and the gate's record (its arms, its
    tags, when) to gates.json; a gate listed before keeps its record (its new rows are added)."""
    lock = require_lock()
    require_b(lock)
    p = out_dir() / 'score_arms.csv'
    if not p.exists():
        raise FileNotFoundError('score_arms.csv: run --part score first')
    arms = pd.read_csv(p).replace({np.nan: None}).to_dict('records')
    for a in arms:
        for k in ('falls', 'moves', 'at_bound', 'compartment_changes', 'holds_odors', 'beyond_chance', 'passes_guard',
                  'below_family', 'at_cost'):
            if isinstance(a.get(k), str):
                a[k] = a[k].lower() == 'true'
    gr = gate_rows(arms, lock)
    rec = _read_json(gates_path()) or dict(gates={})
    rows = []
    for g in GATE_ORDER:
        x = gr[g]
        if not x['rows']:
            continue
        old = (rec['gates'].get(g) or {})
        tags = list(dict.fromkeys((old.get('tags') or []) + [r['tag'] for r in x['rows']]))
        rec['gates'][g] = dict(old, arms=sorted(set(old.get('arms') or []) | set(x['arms'])), tags=tags,
                               cut=x['cut'], listed=old.get('listed') or _now(), updated=_now(), host=_host())
        rows += x['rows']
    _write_json(gates_path(), rec)
    rl = append_reads(rows)
    check_listed(rl, lock)
    log(f"E191 gates: {[(g, len(gr[g]['rows'])) for g in GATE_ORDER]}; {int((rl['wave'] == GATED).sum())} gated reads "
        f"listed")
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables

WRITEUP_VIEWS = 'writeup_views_all8.csv'
WRITEUP_STAGES = 'writeup_stages.csv'
WRITEUP_JSON = 'writeup.json'


def guard_record(F, name: str, wirings: Sequence[str], against: Optional[str] = None) -> dict:
    """E139's class of `name` on `wirings` against all the flies, as E190 a2's `class_on` reads it, with what decides
    it: the change of megamat's stage error on strength and of each stage's error on strength and over every view (rule
    3's guard), each with its standard error and spread, and the stages beyond their spreads; against the family or,
    with `against`, against that name in the family's place (the bars stay the family's). Inside a block where the
    names are registered with E136."""
    F0 = M._e136()
    from experiments import E186_apl_plasticity_rule as E186
    stages = tuple(F0.LOSS_STAGES)
    ws_of = {F0.FAMILY: tuple(F0.WIRINGS), name: tuple(wirings)}
    if against:
        ws_of[against] = tuple(wirings)
    vals = E186.score_values(F, list(ws_of), ws_of, stages)
    if name not in vals['mega'] or (against and against not in vals['mega']):
        return dict(cls=None, why='megamat on the wirings not all read')
    bb = E186.bars(F, stages, vals)
    mega, g_mega = dict(vals['mega']), dict(vals['g_mega'])
    if against:
        mega[F0.FAMILY], g_mega[F0.FAMILY] = mega[against], g_mega[against]
    empty = {F0.FAMILY: {}, name: {}}
    c = F.classify(name, stages, mega, empty, bb['spreads'], {}, {}, None,
                   dict(mega=g_mega, panels=empty, spreads=bb['g_spreads']), wirings=list(wirings))

    def pick(d):
        return {k: d.get(k) for k in ('arm', 'ref', 'change', 'se', 'spread', 'improves', 'worse_than_spread')}
    return dict(cls=c['cls'], improves=bool(c['improves']), against=against or F0.FAMILY, wirings=list(wirings),
                strength=pick(c['megamat']), stages={s: pick(v) for s, v in c['stages'].items()},
                guard={s: pick(c['guard'][s]) for s in stages if s in c['guard']},
                stage_worse=list(c['stage_worse']), guard_worse=list(c['guard_worse']))


def part_writeup(log=print) -> dict:
    """The write-up's tables (no simulation). For the arms read on the eight wirings (gate 'other_wirings') and their
    contexts' bases: every view of each megamat stage against all the flies beside the family's (E189's
    `writeup_views`, writeup_views_all8.csv), and E139's class with what decides it against the family and, beside,
    against the context's base (`guard_record`, writeup.json). For every context's base: megamat's stage error by
    stage on T against half b and half a (E189's `reading_scores`, writeup_stages.csv; step0_bases.csv has them but
    K0L0's and L1's)."""
    t0 = time.time()
    lock = require_lock(check_git=False)
    gates = (_read_json(gates_path()) or {}).get('gates') or {}
    arms = [tuple(str(a).split('-', 1)) for a in (gates.get('other_wirings') or {}).get('arms') or []]
    if not arms:
        raise RuntimeError("gate 'other_wirings' lists no arm: nothing was read on the eight wirings")
    loaders = {}
    for c, a in arms:
        loaders[name_of(c, a)] = loader_of(c, a)
        loaders[name_of(c, LINEAR)] = loader_of(c, LINEAR)
    with registered(loaders) as F:
        views = M._e189().writeup_views(F, list(loaders))
        classes = {name_of(c, a): dict(family=guard_record(F, name_of(c, a), ALL_WIRINGS),
                                       base=guard_record(F, name_of(c, a), ALL_WIRINGS, name_of(c, LINEAR)))
                   for c, a in arms}
    _write_csv(views, WRITEUP_VIEWS)
    ctxs = sorted({str(x) for x in read_list()['context']} - {ONE})
    sc = score_names({name_of(c, LINEAR): loader_of(c, LINEAR) for c in ctxs}, ('T_b', 'T_a'))
    rows = [dict(name=n, reading=rd, **lv) for rd in ('T_b', 'T_a') for n, lv in (sc['level'].get(rd) or {}).items()]
    _write_csv(pd.DataFrame(rows), WRITEUP_STAGES)
    rec = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], classes=classes,
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / WRITEUP_JSON, rec)
    log(f"E191 write-up: {WRITEUP_VIEWS} ({len(views)} rows), {WRITEUP_STAGES} ({len(rows)} rows), "
        f"{WRITEUP_JSON}: {[(n, x['family'].get('cls'), x['base'].get('cls')) for n, x in classes.items()]}")
    return rec


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'amend-b', 'step0', 'identity', 'plan', 'list', 'read', 'score', 'gates',
                             'variants', 'writeup'))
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
    elif a.part == 'amend-b':
        write_amendment_b()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any gated read)', flush=True)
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
    elif a.part == 'score':
        part_score()
    elif a.part == 'gates':
        part_gates()
    elif a.part == 'variants':
        print(f'E191 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        part_writeup()
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves, a.wait_e190)


if __name__ == '__main__':
    main()

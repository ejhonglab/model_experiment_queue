#!/usr/bin/env python3
"""E187, the per-glomerulus gains inside a local APL (experiment_priorities.md E187, planned by a Fable subagent,
claude-fable-5-2, spawned from atlas 2026-12-14 22:40; approved by Tom 2026-12-14 (night), relayed by hal 2026-12-15
03:04; moved in by atlas 2026-12-15 03:05 as first, by Tom's word of 2026-12-14 11:20). The screen's four leading arms
(E183) read again with APL as the hemibrain's 529 arbor units, uncoupled, and as one unit per glomerulus. Reads at fixed
values named beforehand; no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain.

The base: the unrefitted family on T (P3, P4, M2, M3). Each read starts from the family's saved megamat run (E171's
`start_of` of base F, E161's `start_point`) and holds that run's own two response counts (E161's `hold_arm`, E139's
form), as the screen's reads and E162's and E185's reads did.

The contexts (CONTEXTS):
- L0: APL as the 529 units of Pratyush's segmentation of the hemibrain's APL arbor, uncoupled: E162's `build_units` at
  coupling 0 with the hemibrain's tables (E162's U0; its `check_build`), the arm's four unscaled APL weights then set in
  place (as E183's `build_with` sets them) and the tables' support checked again with them; the claws read with
  kcq.apl_units' `UnitsClawReader`. Read on T and on the hemibrain wiring ('real', for the order's part).
- G: one APL unit per glomerulus with boutons in the hemibrain's calyx, each driven by and inhibiting its own
  glomerulus's boutons and claws: E183's `build_with` with the arm's weights, then E185's own channel at beta 1 (E185's
  `channel_tables` on its locked units and 'own' matrix, `set_units`, no coupling); the claws read with E185's
  `ChannelClawReader`. Read on T.
- 'one': the single APL, E183's `hold_and_run` (step 2's controls that the screen did not read).
A context's base is its saved read with no gain: E162's U0 (T and 'real'), E185's ch-own-b100 (T), each loaded under
its own experiment's committed lock; where one is missing at the lock, '<context>-base' is read through this path with
every score 0 (step 'base', at most 9 reads; none when all are saved).

The arms (ARMS): the screen's four (GAINS, E183's arm specs and locked profiles at its doses; the weights E183's
`arm_weights` on E183's `base_weights('F', wiring)`, so an arm's weights are the screen's on every wiring): C at
APL->bouton dose 1, the eight (E) at APL->bouton x2, C reversed at KC->APL dose 1 and C reversed at bouton->APL dose 1,
each in L0 and G (step 1, 36 reads). Step 2 (gated, at most 44 reads): for an arm that moves strength or differs, its
control in the same context (P at APL->bouton dose 1; X8a at APL->bouton x2; P reversed at KC->APL and bouton->APL dose
1) and, under one APL, the controls the screen has no read of (P reversed at the two sites to APL), as
step2_listing.json lists them. Step 3 (gated, at most two arms): listed by the score; its reads go into the lock by
amendment before any of them.

Part I: in each context, every score 0 (E183's `zero_weights`) through the new path on P3 returns the context's saved
base read (E162's U0_megamat_P3, E185's ch-own-b100_megamat_P3): 0 differing spike counts and responses with APL on and
off and the held parameters the saved read's (identity_P3.json, keyed by the lock's sha256, not by olfsysm's build
hash, so that one record serves every host).

The score (`part_score`): on T against the held-out half, E183's classes against the context's base ('moves strength
inside a local APL', 'costs', 'specific' against the control in the same context), 'the local APL changes what the
gain does' against the screen's reads under one APL on the same wirings (`context_classes`), in L0 'the order's'
(`orders_of`, E162's class), the outcome (`outcome_letter`) and the gates' listings (step2_listing.json, score.json's
'step3').

Parts (CLI `--part`): lock; identity [--contexts L0 G]; read --lane <host>-<n> [--step 1|2|base] [--arms ...]
[--reverse] [--max-rss-gb G]; score; list; variants.

Outputs: results/E187_glomerulus_gains_local_apl/ (lock.json, identity_P3.json, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, unit_potentials/<tag>.parquet, step2_listing.json, score_arms.csv,
score.json, variants.csv); runs in outputs/E187_glomerulus_gains_local_apl/read/ and the archive's
data/model_outputs/E187.../read/ (E134's step-3 layout, with <tag>_factors.parquet, <tag>_boutons.parquet and, in a
local context, <tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E187_glomerulus_gains_local_apl --part lock     # from a clean worktree; commit
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E187_glomerulus_gains_local_apl --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E187_glomerulus_gains_local_apl --part read --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E187_glomerulus_gains_local_apl --part score
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import re
import socket
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from kcq import apl_units as AU

EXPERIMENT = 'E187_glomerulus_gains_local_apl'
SCRIPT = 'experiments/E187_glomerulus_gains_local_apl.py'
LOCK_COPY = H.HERE / 'experiments' / 'E187_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 22:40'
CANONICAL_NAME = 'the per-glomerulus gains inside a local APL'
ENTRY = ("experiment_priorities.md item E187 (planned by " + PLANNER + "; proposed by atlas 2026-12-14 22:58; approved "
         "by Tom 2026-12-14 (night), relayed by hal in chat.md 2026-12-15 03:04; moved in by atlas 2026-12-15 03:05)")
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
BASE = 'F'
IDENTITY_WIRING = 'P3'
HEMIBRAIN = 'real'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0

# the contexts and their bases (the saved reads with no gain)
CONTEXTS: Tuple[str, ...] = ('L0', 'G')
ONE = 'one'
L0_COUPLING = '0'                 # E162's coupling name; its value 0.0 (uncoupled)
L0_TABLES = 'hemibrain'
G_ARM = 'ch-own-b100'             # E185's own channel at beta 1
G_MATRIX, G_BETA = 'own', 1.0
SAVED_BASE: Dict[str, str] = {'L0': 'U0', 'G': G_ARM}
CONTEXT_WORDS: Dict[str, str] = {
    'L0': ("APL as the 529 units of Pratyush's segmentation of the hemibrain's APL arbor, uncoupled (E162's U0: "
           "`build_units` at coupling 0, the hemibrain's tables)"),
    'G': ("APL as one unit per glomerulus, each driven by and inhibiting its own glomerulus's boutons and claws (E185's "
          "own channel at beta 1, ch-own-b100)"),
    ONE: "the single APL (E183's path)",
}

# the screen's four arms (E183's names) and their controls; the controls the screen has no read of are E187's own
GAINS: Tuple[str, ...] = ('F-C-aplbouton-d1', 'F-E-aplbouton-x2', 'F-Cr-kcapl-d1', 'F-Cr-boutonapl-d1')
CONTROL_OF: Dict[str, str] = {'F-C-aplbouton-d1': 'F-P-aplbouton-d1', 'F-E-aplbouton-x2': 'F-X8a-aplbouton-x2',
                              'F-Cr-kcapl-d1': 'F-Pr-kcapl-d1', 'F-Cr-boutonapl-d1': 'F-Pr-boutonapl-d1'}
# E187's own control gains (P reversed at the two sites to APL, as C reversed is: the P profile times -1 at dose 1)
OWN_GAINS: Dict[str, Tuple[str, str, str, int]] = {'F-Pr-kcapl-d1': ('P', 'kcapl', 'd1', -1),
                                                   'F-Pr-boutonapl-d1': ('P', 'boutonapl', 'd1', -1)}
GAIN_WORDS: Dict[str, str] = {
    'F-C-aplbouton-d1': 'C at APL->bouton, dose 1', 'F-E-aplbouton-x2': 'the eight (E) at APL->bouton, x2',
    'F-Cr-kcapl-d1': 'C reversed at KC->APL, dose 1', 'F-Cr-boutonapl-d1': 'C reversed at bouton->APL, dose 1',
    'F-P-aplbouton-d1': 'P (C permuted) at APL->bouton, dose 1', 'F-X8a-aplbouton-x2': 'a random eight (X8a) at '
    'APL->bouton, x2', 'F-Pr-kcapl-d1': 'P reversed at KC->APL, dose 1',
    'F-Pr-boutonapl-d1': 'P reversed at bouton->APL, dose 1'}
PROFILES: Tuple[str, ...] = ('C', 'E', 'P', 'X8_1')
NAME_RE = re.compile(r'^[A-Za-z0-9-]+$')

# the bars (the screen's, E183's)
BAR_STAGE = 0.020
CO_SPREAD = 0.64
CO_SPREAD_MATCHED = 0.74
CO_ON = 3
SE_TIMES = 2.0
STEP3_MAX = 2


@dataclass(frozen=True)
class ArmSpec:
    """One arm of E187.

    Attributes:
        name: '<context>-<gain without its base>', e.g. 'L0-C-aplbouton-d1', 'G-Cr-kcapl-d1', 'one-Pr-kcapl-d1';
            '<context>-base' for a context's own base read (only where no saved run exists).
        context: 'L0', 'G' or 'one'.
        gain: the screen's arm whose profile parts it applies ('F-C-aplbouton-d1', ...), or E187's own one-APL
            control ('F-Pr-kcapl-d1', 'F-Pr-boutonapl-d1'); '' for a base.
        step: '1', '2' (controls, gated) or 'base'.
        role: 'test', 'control' or 'base'.
        control: the arm(s) in the same context its 'specific' is read against.
        description: in plain words.
    """
    name: str
    context: str
    gain: str
    step: str
    role: str = 'test'
    control: Tuple[str, ...] = ()
    description: str = ''


def arm_name(context: str, gain: str) -> str:
    """'<context>-<gain without its leading base>', e.g. ('L0', 'F-C-aplbouton-d1') -> 'L0-C-aplbouton-d1'."""
    if not gain.startswith(f'{BASE}-'):
        raise ValueError(f'{gain=}')
    return f'{context}-{gain[len(BASE) + 1:]}'


def _arms() -> List[ArmSpec]:
    out = []
    for ctx in CONTEXTS:
        for g in GAINS:
            out.append(ArmSpec(arm_name(ctx, g), ctx, g, '1', 'test', (arm_name(ctx, CONTROL_OF[g]),),
                               f'{GAIN_WORDS[g]}, in {ctx}'))
    for ctx in CONTEXTS:
        for g in GAINS:
            c = CONTROL_OF[g]
            out.append(ArmSpec(arm_name(ctx, c), ctx, c, '2', 'control', (), f'{GAIN_WORDS[c]}, in {ctx}'))
    for c in OWN_GAINS:
        out.append(ArmSpec(arm_name(ONE, c), ONE, c, '2', 'control', (), f'{GAIN_WORDS[c]}, under one APL'))
    for ctx in CONTEXTS:
        out.append(ArmSpec(f'{ctx}-base', ctx, '', 'base', 'base', (), f'{ctx} with no gain (every score 0)'))
    return out


ARMS: Dict[str, ArmSpec] = {a.name: a for a in _arms()}
STEP1: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == '1')
STEP2: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == '2')

CLASSES: Dict[str, str] = {
    'moves_strength': ("moves strength inside a local APL: megamat's stage error on T against the held-out half under "
                       "the context's base by more than 0.020 and twice its standard error (the SD of the per-wiring "
                       "changes over sqrt(4)); E183's `strength_classes` against the context's base"),
    'changes_what_the_gain_does': (
        "the local APL changes what the gain does: the arm's change in its context (against the context's base on the "
        "same wiring) differs from its change under one APL (the screen's read against the family on the same wiring "
        "of T) by more than 0.020 on megamat's stage error and twice the standard error of the per-wiring differences "
        "(the SD over sqrt(4); either direction), or by more than 0.64 on the co-response's error (0.74 at matched "
        "response rates) on three of T's four wirings by both readings"),
    'costs': ("the screen's, against the context's base: megamat's stage error worse beyond 0.020, or any megamat stage "
              "beyond its bar (pn_dendrite 0.045, pn_bouton 0.015, kc_claw 0.017, kc_soma 0.057)"),
    'specific': ("the screen's, against the control in the same context: the arm's change in the stage error below "
                 "the control's by more than 0.020, or its co-response error below the control's by more than 0.64 on "
                 "three of four wirings (record reading); E183's `specific_of`"),
    'the_orders': ("in L0, the hemibrain wiring's change (against U0 on the hemibrain wiring) outside the range of T's "
                   "four changes by more than the bar: 0.020 on megamat's stage error, and 0.64 on the co-response's "
                   "|error| (E162's class, two quantities; no permuted units are read here)"),
    'moves_coresponse': ("beside, gating nothing: the screen's co-response move against the context's base (its error "
                         "falls by more than 0.64, 0.74 at matched response rates, on three of T's four wirings by both "
                         "readings; E183's `co_classes`)"),
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c) that applies',
    'z': 'An identity fails (1 in 40). It stops.',
    'a': ('A gain moves strength inside a local APL at no cost and is specific (1 in 20). It goes to Tom: a map at that '
          'site in that context is his to open.'),
    'b': ('A local APL changes what a gain does, and nothing moves strength at no cost (1 in 8). The note says which '
          'arm, which context and what pays.'),
    'c': ("No arm's change differs (4 in 5). Static per-glomerulus gains do inside a local APL what they do under one "
          'APL. The combination is closed at fixed profiles, by place and by glomerulus.'),
}
STEPS: Dict[str, str] = {
    '1': ("36 reads: the four arms in L0 on T and on the hemibrain wiring (20), and in G on T (16); a context's base is "
          "its saved read, or '<context>-base' read again through the new path where none is saved (at most 9)"),
    '2': ("gated, at most 44 reads: for each arm that moves strength or differs, its control in that context (L0 on T "
          "and the hemibrain wiring, G on T), and under one APL on T where the screen has no read (P reversed at "
          "KC->APL and bouton->APL)"),
    '3': ("gated, at most two arms: a mover that is specific is read at the APL16 input and at validation2 on T, in its "
          "context; its reads and their classes go into the lock by amendment before any of them"),
}
# where the entry is silent and this code chose
STATEMENTS: Tuple[str, ...] = (
    "Each read starts from the family's saved megamat run (E171's start_of of base F) and holds that run's own two "
    "response counts, as the screen's, E162's and E185's reads did, so an arm and its context's base are held at the "
    "same counts.",
    "Part I: in each context every score 0 (E183's zero_weights) through the new path on P3 against the saved base "
    "read: 0 differing spike counts and responses with APL on and off, and the held parameters of both conditions "
    "equal to the saved read's; the hold's factors and the units' potentials (largest absolute difference) are "
    "recorded beside. The record is keyed by the lock's sha256 (not by olfsysm's build hash).",
    "The weights: E183's arm_weights on E183's base_weights('F', wiring), the doses computed per wiring on the site's "
    "units as in the screen, so in every context an arm's four unscaled weights are the screen's on that wiring; the "
    "unit tables carry shares only and do not change with a gain.",
    "The weights are computed at read time on the reading host, as the screen's were. numpy's exp is dispatched by CPU "
    "and differs in the last bits between hosts (atlas against viki on P3, checked before the lock: C at "
    "APL->bouton dose 1 on 8 of 389 boutons, C reversed at KC->APL on 61 KCs' sums, at most 4.4e-16 relative; the "
    "base weights and the x2 arms equal), so an arm's weights equal the screen's on the same wiring to that rounding, "
    "as the screen's own reads differ between its hosts; each read records its four cells' sha256. Part I is exact "
    "by construction: every score 0 puts no exp on the weights.",
    "L0's build: E162's build_units at coupling 0 with the hemibrain's tables and E162's check_build, then the four "
    "unscaled weights set in place (as E183's build_with sets them) and the tables' support checked again with the "
    "arm's weights; claws read with kcq.apl_units' UnitsClawReader.",
    "G's build: E183's build_with with the arm's weights, then E185's channel_tables on E185's locked units with the "
    "'own' matrix at beta 1 and set_units (no coupling); claws read with E185's ChannelClawReader.",
    "Every read in a local context checks that its threshold factor is 1 and its APL-off run is the family's, count for "
    "count (E162's apl_off_check).",
    "'Moves' (step 2's gate, step 3's 'mover') is the entry's one class of movement, 'moves strength inside a local "
    "APL'; the screen's co-response move is computed beside and gates nothing (the co-response chooses nothing).",
    "'Changes what the gain does', the co-response's part: the screen's two readings and bars (0.64 of record, 0.74 at "
    "matched response rates: E183's CO_SPREAD and CO_SPREAD_MATCHED) on the absolute difference of the per-wiring "
    "changes, on three of T's four wirings by both readings; the stage error's part: the absolute mean difference over "
    "T beyond 0.020 and twice its standard error, either direction.",
    "The context class reads T only: the screen read no arm on the hemibrain wiring, which enters 'the order's' alone "
    "(stage error with the bar 0.020, the co-response's |error| with 0.64; no permuted units are read here, so E162's "
    "permuted check does not apply).",
    "Step 2's controls: P at APL->bouton dose 1 for C there, X8a at APL->bouton x2 for the eight, P reversed (the P "
    "profile times -1 at dose 1) at KC->APL and bouton->APL for C reversed there; in L0 on T and the hemibrain wiring, "
    "in G on T; under one APL on T only where the screen has no read (P reversed at the two sites to APL, 8 reads), "
    "through E183's hold_and_run. At most 44 reads.",
    "Step 3 is listed by the score (at most two specific movers, the lowest megamat stage error change first); its "
    "reads and classes go into the lock by amendment before any of them, as E183's amendment a2 did: the entry fixes "
    "neither G's base on the two panels nor what the 16 reads an arm are.",
    "Megamat's stage error and each stage's, as the classes read them: the mean over T's four wirings of the per-wiring "
    "values against the held-out half (E136's 'mean' row; the family's 1.049); the error of the wirings' mean views is "
    "reported beside (the screen's statement).",
    "The context bases are the saved reads (E162's U0 on T and the hemibrain wiring, E185's ch-own-b100 on T), each "
    "loaded under its own experiment's committed lock and its files' sha256 the lock's; where one is missing at the "
    "lock, '<context>-base' is read with every score 0 (step 'base').",
    "The outcome: (a) where an arm moves strength at no cost and is specific; else (b) where any arm's change differs "
    "(the note names any arm that moves strength at no cost but is not specific); else (c). An arm that moves strength "
    "at no cost with its control not read makes the outcome wait on step 2.",
)
OPEN_POINTS: Tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E187_glomerulus_gains_local_apl/ (created)."""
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
    """The local run folder and the archive's (outputs/E187.../read/, data/model_outputs/E187.../read/)."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def fresh(*dirs: Path) -> None:
    """Makes the NFS client fetch each folder's attributes again (close-to-open: opening a folder revalidates it), so
    that a file another host wrote since is found and not a cached 'not found'. atlas mounts the shared directory with
    acdirmin=acdirmax=1800: a lookup that missed stayed missed for up to 30 min there, and the score of 06:35
    (2026-12-15) did not see step 2's 13 control reads that its score of 06:10 had looked up before they existed. A
    folder that cannot be opened is passed over."""
    for d in dirs:
        try:
            fd = os.open(str(d), os.O_RDONLY | os.O_DIRECTORY)
        except OSError:
            continue
        os.close(fd)


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    return x.item() if hasattr(x, 'item') else str(x)


def _js(x):
    return json.loads(json.dumps(x, default=_json_default))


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


def _e162():
    from experiments import E162_local_apl as E162
    return E162


def _e171():
    from experiments import E171_oracle_coresponders_stages as E171
    return E171


def _e183():
    from experiments import E183_glomerulus_apl_screen as E183
    return E183


def _e185():
    from experiments import E185_glomerulus_apl_channels as E185
    return E185


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


def _t_wirings() -> Tuple[str, ...]:
    from experiments import E136_stage_population_fit as F
    return tuple(F.T_WIRINGS)


# ---------------------------------------------------------------------------
# names

def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'L0-C-aplbouton-d1_megamat_real' (megamat only: step 3's panels come by
    amendment)."""
    if arm not in ARMS or panel != PANEL or '_' in arm or not NAME_RE.match(arm):
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(arm, panel, wiring) of a read tag."""
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, wiring, panel)
    return arm, panel, wiring


def context_wirings(context: str) -> Tuple[str, ...]:
    """A context's wirings: T and the hemibrain wiring for L0, T for G and the single APL."""
    if context == 'L0':
        return _t_wirings() + (HEMIBRAIN,)
    if context in ('G', ONE):
        return _t_wirings()
    raise ValueError(f'{context=}')


def one_apl_of(gain: str) -> str:
    """The name of a gain's read under one APL: the screen's arm (E183's name) where the screen read it, else E187's
    own ('one-Pr-...')."""
    return arm_name(ONE, gain) if gain in OWN_GAINS else gain


def planned_reads(step: str = '1', arms: Optional[Sequence[str]] = None,
                  listing: Optional[Mapping] = None, missing_bases: Optional[Mapping] = None) -> List[Tuple[str, str]]:
    """(arm, wiring) of a step's reads in a forward lane's order: step 1's 36 (per arm in STEP1's order, per wiring of
    its context); step 2's as `listing` (step2_listing.json's 'reads') names them, in STEP2's order; 'base', the
    context bases' wirings that `missing_bases` (the lock's 'missing_bases': context -> wirings) names. `arms` a
    subset."""
    if step == '1':
        order = STEP1
        jobs = [(a, w) for a in order for w in context_wirings(ARMS[a].context)]
    elif step == '2':
        want = set(map(tuple, (listing or {}).get('reads') or []))
        jobs = [(a, w) for a in STEP2 for w in context_wirings(ARMS[a].context) if (a, w) in want]
    elif step == 'base':
        jobs = [(f'{c}-base', w) for c in CONTEXTS for w in context_wirings(c) if w in set((missing_bases or {})
                                                                                            .get(c) or ())]
    else:
        raise ValueError(f'{step=}')
    if arms is not None:
        bad = [a for a in arms if a not in ARMS]
        if bad:
            raise ValueError(f'not arms of E187: {bad}')
        jobs = [(a, w) for a, w in jobs if a in set(arms)]
    return jobs


# ---------------------------------------------------------------------------
# the weights

def gain_spec(gain: str):
    """The E183 `ArmSpec` of a gain: the screen's own (E183's ARMS) or E187's own control (OWN_GAINS)."""
    E183 = _e183()
    if gain in OWN_GAINS:
        prof, site, dose, sign = OWN_GAINS[gain]
        return E183.ArmSpec(gain, BASE, (E183.Part(prof, site, dose, sign),), 'E187', 'control')
    return E183.ARMS[gain]


def arm_weights(arm: str, wiring: str, lock: Optional[Mapping] = None
                ) -> Tuple[Dict[str, pd.Series], Dict[str, pd.Series], pd.DataFrame, dict]:
    """An arm's four unscaled APL weights on a wiring: E183's `arm_weights` of its gain's parts on E183's
    `base_weights('F', wiring)`, the profiles' files checked against `lock`'s sha256 where given; a base's are E183's
    `zero_weights` (every score 0). Returns (weights, base weights, the wiring's claw x bouton matrix, factor
    record)."""
    E183 = _e183()
    spec = ARMS[arm]
    bw, W = E183.base_weights(BASE, wiring)
    if not spec.gain:
        return E183.zero_weights(bw, W), bw, W, dict(parts=[], cells=[])
    g = gain_spec(spec.gain)
    profs = E183.load_profiles(sorted({p.profile for p in g.parts}), lock)
    w, rec = E183.arm_weights(g, bw, W, profs)
    return w, bw, W, rec


def _set_cells(built, weights: Mapping[str, pd.Series]) -> None:
    """The four unscaled APL weights set in place in a built simulator (E183's `build_with`'s step), the arrays' sha256
    and whether each was the base's before recorded in its info."""
    E183 = _e183()
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    shas, before = {}, {}
    for name in E183.CELLS:
        w = weights[name]
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        before[name] = E183._sha(c.ravel())
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
        shas[name] = E183._sha(w.to_numpy())
    built.info.update(base=BASE, e183_weights_sha256=shas, e183_built_weights_sha256=before)


def _au_weights(weights: Mapping[str, pd.Series]) -> Dict[str, pd.Series]:
    """E183's cells by kcq.apl_units' names ('wAPLKC_unscaled' -> 'wAPLKC')."""
    return {k[:-len('_unscaled')]: v for k, v in weights.items()}


def e185_lock() -> dict:
    """E185's committed lock (its units and pair matrices)."""
    return _e185().require_lock()


def g_mixing(lock185: Mapping) -> pd.DataFrame:
    """G's mixing: E185's 'own' matrix at beta 1, as E185's lock holds it (the identity over its units)."""
    E185 = _e185()
    return E185.mixing(E185.matrix_from_lock(lock185, G_MATRIX), G_BETA)


def build_context(context: str, wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series],
                  W: pd.DataFrame, lock185: Optional[Mapping] = None):
    """The family's model in a context on megamat's input at `params` with `weights` as its four unscaled APL weights:
    L0 E162's `build_units` at coupling 0 (its `check_build`), the weights then set in place and the hemibrain tables'
    support checked again with them; G E183's `build_with` then E185's own-channel tables (`channel_tables`,
    `set_units`); 'one' E183's `build_with`. Returns (built, claw reader or None, build record or None)."""
    E183 = _e183()
    if context == ONE:
        return E183.build_with(BASE, wiring, dict(params), weights), None, None
    if context == 'L0':
        E162 = _e162()
        built = E162.build_units(wiring, PANEL, dict(params), E162.coupling_value(L0_COUPLING), L0_TABLES)
        rec = dict(E162.check_build(built, L0_TABLES))
        _set_cells(built, weights)
        mp, rv, _ = built.vars()
        if int(mp.kc.n_apl_units) != int(rec['n_units']):
            raise RuntimeError(f"{mp.kc.n_apl_units} units in olfsysm, the build's {rec['n_units']}")
        sup = AU.support(AU.tables_of(rv, L0_TABLES), _au_weights(weights))
        AU.check_support(sup)
        rec.update(support_arm=sup, coupling=L0_COUPLING, coupling_value=E162.coupling_value(L0_COUPLING))
        return built, AU.UnitsClawReader(), rec
    if context == 'G':
        E185 = _e185()
        from experiments import E75_glomerulus_apl_profile as E75
        lk = lock185 if lock185 is not None else e185_lock()
        units = [str(u) for u in lk['units']]
        mix = g_mixing(lk)
        built = E183.build_with(BASE, wiring, dict(params), weights)
        tables = E185.channel_tables(W, units, mix, name=f'{G_ARM}@{wiring}')
        rec = E185.set_units(built, tables)
        reader = E185.ChannelClawReader(mix.to_numpy(), E185.unit_index(units, E75.claw_glomeruli(W).to_numpy(), 'claws'),
                                        E185.unit_index(units, W.columns.get_level_values('glomerulus'), 'boutons'))
        rec.update(units=units, matrix=G_MATRIX, beta=G_BETA, mix_sha256=E183._sha(mix.to_numpy()))
        return built, reader, rec
    raise ValueError(f'{context=}')


def potentials_of(context: str, records: Sequence[Mapping], build: Mapping) -> pd.DataFrame:
    """The units' potentials of a read's two runs (kcq.apl_units.RECORDS): E162's table for L0, E185's for G."""
    if context == 'L0':
        return _e162().potentials_table(list(records), int(build['n_units']))
    return _e185().potentials_table(list(records), build['units'])


def hold_and_run(context: str, wiring: str, weights: Mapping[str, pd.Series], W: pd.DataFrame, label: str,
                 lock185: Optional[Mapping] = None) -> dict:
    """A context's model with `weights` from the family's saved megamat run on the wiring, both response counts held
    at that run's own (E161's `family_counts` and `hold_arm`), in a local context E162's APL-off check, both conditions
    run with every stage saved and the claws read with their own unit's inhibition, which must give the hold's outputs
    exactly; under one APL E183's `hold_and_run`. Returns dict(out, hold, params, params_off, targets, read_targets,
    built, start_run, start_params, thresholds, build, apl_off, potentials, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171 = _e161(), _e171()
    if context == ONE:
        rr = _e183().hold_and_run(BASE, wiring, weights, label)
        rr.update(build=None, apl_off=None, potentials=None)
        return rr
    t0 = time.time()
    with _family_module() as F:
        rlock = R.require_lock()
        p0, start = E171.start_of(BASE, wiring, PANEL)
        orn = B.panel_input(PANEL)
        read_targets = F.read_targets(wiring, PANEL, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, reader, build = build_context(context, wiring, p0, weights, W, lock185)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hold['on'][0].size} entries, the saved run {size}")
    off = _e162().apl_off_check(hold, start)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    pot = potentials_of(context, list(AU.RECORDS), build)
    AU.RECORDS.clear()
    if context == 'G':
        build['factored_checks'] = reader.checks
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=build,
                apl_off=off, potentials=pot, seconds=round(time.time() - t0, 1), peak_rss_gb=_peak_rss_gb())


def context_check(context: str, lock: Optional[Mapping]) -> Optional[dict]:
    """RuntimeError unless a context's units are the lock's: L0's tables E162's hemibrain tables of the lock (which
    E162's `check_build` checks every build against); G E185's committed lock and its own-channel mixing the lock's.
    Returns E185's lock for G (None otherwise, or without `lock`)."""
    if lock is None or context == ONE:
        return None
    c = (lock.get('contexts') or {}).get(context) or {}
    if context == 'L0':
        if _e162().HEMIBRAIN_TABLES_SHA256 != c.get('tables_sha256'):
            raise RuntimeError("E162's hemibrain tables are not the lock's")
        return None
    lk = e185_lock()
    if lk['sha256'] != (lock.get('locks') or {}).get('e185') or _e183()._sha(g_mixing(lk).to_numpy()) != \
            c.get('mix_sha256') or [str(u) for u in lk['units']] != c.get('units'):
        raise RuntimeError("E185's lock, units or own-channel mixing are not the lock's")
    return lk


def run_read(arm: str, wiring: str, lock: Optional[Mapping] = None, label: str = 'E187') -> dict:
    """One read without claiming or saving: the arm's weights (`arm_weights`) through `hold_and_run` in its context
    (`context_check` first, with `lock`); adds 'weights', 'base_weights', 'W' and 'factor_record'."""
    spec = ARMS[arm]
    lk185 = context_check(spec.context, lock)
    w, bw, W, rec = arm_weights(arm, wiring, lock)
    rr = hold_and_run(spec.context, wiring, w, W, label=f'{label} {read_tag(arm, wiring)}', lock185=lk185)
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# the context bases (the saved reads with no gain)

def saved_base_run(context: str, wiring: str):
    """A context's saved base read on a wiring (E162's U0, E185's ch-own-b100), loaded under its experiment's committed
    lock; None if absent."""
    pt = SimpleNamespace(arm=SAVED_BASE[context], panel=PANEL, wiring=wiring, half=None)
    if context == 'L0':
        return _e162().load_variant_run(pt)
    if context == 'G':
        return _e185().load_variant_run(pt)
    raise ValueError(f'{context=}')


def saved_potentials(context: str, wiring: str) -> Optional[pd.DataFrame]:
    """A saved base read's units' potentials (<tag>_unit_potentials.parquet in its experiment's read folders)."""
    if context == 'L0':
        E162 = _e162()
        tag, dirs = E162.read_tag(L0_COUPLING, L0_TABLES, PANEL, wiring), E162.read_dirs()
    else:
        E185 = _e185()
        tag, dirs = E185.read_tag(G_ARM, wiring), E185.read_dirs()
    for d in dirs:
        p = Path(d) / f'{tag}_unit_potentials.parquet'
        if p.exists():
            return pd.read_parquet(p)
    return None


def _files_sha(run) -> Dict[str, str]:
    return {Path(f['path']).name: f['sha256'] for f in (run.files or []) if isinstance(f, Mapping) and 'sha256' in f}


def load_base_run(pt, claw_after: bool = False):
    """The run of a context's base ('L0-base', 'G-base') for E136's score functions: its saved read, its files the
    lock's, else E187's own base read; None if neither."""
    ctx = str(pt.arm).split('-')[0]
    lock = require_lock(check_git=False)
    run = saved_base_run(ctx, pt.wiring)
    if run is not None:
        rec = ((lock.get('bases') or {}).get(ctx) or {}).get(pt.wiring) or {}
        if rec.get('files') and rec['files'] != _files_sha(run):
            raise RuntimeError(f"{ctx}'s saved base on {pt.wiring} is not the lock's (its files' sha256 differ)")
        return run
    return load_variant_run(pt, claw_after)


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def _frame_max_abs(a: Optional[pd.DataFrame], b: Optional[pd.DataFrame]) -> Optional[float]:
    if a is None or b is None:
        return None
    if a.shape != b.shape:
        return float('nan')
    return float(np.max(np.abs(a.to_numpy(dtype=float) - b.to_numpy(dtype=float)))) if a.size else 0.0


def identity_record(rr: Mapping, saved, context: str, saved_pot: Optional[pd.DataFrame] = None) -> dict:
    """Part I's record of one context (pure on its inputs): the differing spike counts and responses with APL on and
    off against the saved base read, whether the held parameters of both conditions are the saved read's, the hold's
    factors beside the saved read's, the units' potentials' largest absolute difference (beside); 'exact' when every
    count is 0 and both parameter sets are equal."""
    from kcq import stage_readings as R
    E161 = _e161()
    info = saved.info or {}
    sh = info.get('hold') or {}
    rec = dict(context=context, saved=saved.tag, saved_source=saved.source, saved_lock_sha256=info.get('lock_sha256'),
               differ={f'{c}_{k}': E161._differ(rr['out'][c][k], saved.conditions[c][k])
                       for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
               params_equal_saved=_js(rr['params']) == _js(info.get('params')),
               params_off_equal_saved=_js(rr['params_off']) == _js(info.get('params_off')),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), saved_thr_factor=sh.get('thr_factor'),
               saved_apl_factor=sh.get('apl_factor'), saved_hold_n_sims=sh.get('n_sims'),
               potentials_max_abs_diff=_frame_max_abs(rr.get('potentials'), saved_pot))
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()) and rec['params_equal_saved']
                        and rec['params_off_equal_saved'])
    return rec


def identity_on(context: str, wiring: str = IDENTITY_WIRING, write: bool = True) -> dict:
    """Part I: a context with every score 0 (E183's `zero_weights`) through the new path against its saved base read on
    `wiring` (E162's U0_megamat_P3, E185's ch-own-b100_megamat_P3; `identity_record`). Written to identity_P3.json,
    merged with the other context's record, under the committed lock's sha256."""
    E183 = _e183()
    lock = require_lock()
    t0 = time.time()
    rec = dict(context=context, wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               hold_form=_e161().HOLD_FORM, lock_sha256=lock['sha256'], **_commits())
    try:
        bw, W = E183.base_weights(BASE, wiring)
        zw = E183.zero_weights(bw, W)
        rec['weights_are_base'] = bool(all(np.array_equal(zw[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
        saved = saved_base_run(context, wiring)
        if saved is None:
            raise FileNotFoundError(f'{context}: no saved base read on {wiring}')
        rr = hold_and_run(context, wiring, zw, W, label=f'E187 identity {context}_{wiring}',
                          lock185=context_check(context, lock))
        info = rr['built'].info
        rec.update(identity_record(rr, saved, context, saved_potentials(context, wiring)),
                   built_weights_were_base={c: info['e183_built_weights_sha256'][c] == info['e183_weights_sha256'][c]
                                            for c in E183.CELLS},
                   build={k: v for k, v in (rr['build'] or {}).items() if k not in ('units',)},
                   seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
        rec['exact'] = bool(rec['exact'] and rec['weights_are_base'])
        del rr
        gc.collect()
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        rec.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
    rec['seconds_total'] = round(time.time() - t0, 1)
    print(f"E187 identity {context} {wiring}: exact {rec['exact']}, differ {rec.get('differ')}, params equal "
          f"{rec.get('params_equal_saved')} / {rec.get('params_off_equal_saved')}, hold x{rec.get('thr_factor')} / "
          f"x{rec.get('apl_factor')} (saved x{rec.get('saved_apl_factor')}), potentials "
          f"{rec.get('potentials_max_abs_diff')}, {rec['seconds_total']:.0f} s{', ' + rec['error'] if 'error' in rec else ''}",
          flush=True)
    if write:
        old = _read_json(identity_path(wiring))
        ctxs = dict(old.get('contexts') or {})
        ctxs[context] = rec
        _write_json(identity_path(wiring), dict(wiring=wiring, contexts=ctxs,
                                                exact={c: bool(r.get('exact')) for c, r in ctxs.items()}))
    return rec


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256 and those it was written over (its amendments')."""
    out = {lock.get('sha256')}
    out |= {w.get('previous_lock_sha256') for w in (lock.get('amendment_writings') or [])}
    return {x for x in out if x}


def identity_state(context: str, lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' or 'missing': part I of a context under the committed lock (identity_P3.json, keyed by the
    lock's sha256 or one it was amended from); under one APL the screen's part I of the family (E183's)."""
    if context == ONE:
        return _e183().identity_state(BASE)
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = ((_read_json(identity_path()).get('contexts') or {}).get(context)) or {}
    if not rec or rec.get('lock_sha256') not in _lock_chain(lock):
        return 'missing'
    return 'exact' if rec.get('exact') is True else 'failed'


# ---------------------------------------------------------------------------
# the reads

def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def save_read(arm: str, wiring: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet, <tag>_boutons.parquet and
    (local contexts) <tag>_unit_potentials.parquet beside, its row in reads_<host>_<lane>.csv and its provenance in
    provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183 = _e161(), _e183()
    tag = read_tag(arm, wiring)
    spec = ARMS[arm]
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    g = gain_spec(spec.gain) if spec.gain else None
    prof = sorted({q.profile for q in g.parts}) if g else []
    prof_sha = {n: lock['profiles'][n]['sha256'] for n in prof}
    build = rr.get('build') or {}
    info = _js(dict(model='C2', wiring=wiring, panel=PANEL, reading='read', arm=arm, context=spec.context,
                    gain=spec.gain, step=spec.step, spec=asdict(spec), gain_spec=asdict(g) if g else None,
                    params=p, params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                    hold_form=E161.HOLD_FORM, factor_record=rr['factor_record'], profiles_sha256=prof_sha,
                    apl_unit_build={k: v for k, v in build.items() if k != 'units'} if build else None,
                    apl_off=rr.get('apl_off'),
                    hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
        if rr.get('potentials') is not None:
            _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    if rr.get('potentials') is not None:
        _put_parquet(rr['potentials'], out_dir() / 'unit_potentials' / f'{tag}.parquet')
    fr = rr['factor_record']['parts']
    row = dict(tag=tag, arm=arm, context=spec.context, gain=spec.gain, step=spec.step, role=spec.role,
               sites='+'.join(q.site for q in g.parts) if g else '', profiles='+'.join(prof),
               doses='+'.join(q.dose for q in g.parts) if g else '',
               signs='+'.join(str(q.sign) for q in g.parts) if g else '', panel=PANEL, wiring=wiring,
               hold_form=E161.HOLD_FORM, n_units=int(build.get('n_units', 1)), tables_sha256=build.get('tables_sha256'),
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               apl_off_spike_counts_differ=(rr.get('apl_off') or {}).get('apl_off_spike_counts_differ'),
               apl_off_responses_differ=(rr.get('apl_off') or {}).get('apl_off_responses_differ'),
               multipliers=json.dumps([r['applied_multiplier'] for r in fr]),
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               wKCAPL_sum_ratio=float(tab.wKCAPL_kc.sum() / tab.wKCAPL_kc_base.sum()),
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS},
               **E183.read_coresponse(rr, tag, wiring),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], profiles_sha256=json.dumps(prof_sha), **_commits())
    if rr.get('potentials') is not None:
        pot_on = rr['potentials'].xs('on', level='condition').to_numpy(dtype=float)
        m = pot_on.mean(axis=1)
        row['unit_potential_cv_on'] = float(np.nanmean(pot_on.std(axis=1) / np.where(m > 0, m, np.nan)))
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
    released on failure), refused until its context's part I is exact: `run_read`, then `save_read`."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring)
    if done is not None and tag in done:
        return None
    ctx = ARMS[arm].context
    st = identity_state(ctx, lock)
    if st != 'exact':
        raise RuntimeError(f'{tag}: part I of {ctx} on {IDENTITY_WIRING} is {st}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E187 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, wiring, lock)
        row = save_read(arm, wiring, rr, lane, lock)
        print(f"E187 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations, co-response error {row.get('co_error', float('nan')):.3f}",
              flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def step2_listing_path() -> Path:
    return out_dir() / 'step2_listing.json'


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a step's reads (`planned_reads`; step 2's from step2_listing.json, the bases' from the lock's
    'missing_bases'), reversed with `reverse`, skipping what is done or claimed elsewhere, under the committed lock
    (with the code's arms) and each context's exact part I (a failed one stops the lane: outcome (z); a missing one
    makes its context's reads wait). After a read, once the memory passes `max_rss_gb`, the process exits with
    EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    _same_arms(lock)
    if step == '3':
        raise NotImplementedError("step 3's reads go into the lock by amendment once the score lists a specific mover")
    fresh(out_dir())
    jobs = planned_reads(step, arms, _read_json(step2_listing_path()), lock.get('missing_bases'))
    states = {c: identity_state(c, lock) for c in sorted({ARMS[a].context for a, _ in jobs})}
    if any(v == 'failed' for v in states.values()):
        raise RuntimeError(f'part I failed: {states} (outcome (z)); no read runs')
    waiting = {c for c, v in states.items() if v != 'exact'}
    if waiting:
        log(f'E187 lane {lane}: part I of {sorted(waiting)} is not recorded under this lock; their reads wait')
    n = 0
    for a, w in (jobs[::-1] if reverse else jobs):
        if ARMS[a].context in waiting:
            continue
        row = read(a, w, lane, lock, reclaim, set(reads_table().tag))
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E187 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E187 lane {lane} step {step}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every planned read (step 1, step 2 as listed, the bases' where missing) with its state (done, claimed,
    open)."""
    done = set(reads_table().tag)
    cdir = out_dir() / 'claims'
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    try:
        missing = require_lock(check_git=False).get('missing_bases')
    except PermissionError:
        missing = None
    rows = []
    for step in ('1', '2', 'base'):
        for i, (a, w) in enumerate(planned_reads(step, listing=_read_json(step2_listing_path()), missing_bases=missing)):
            t = read_tag(a, w)
            rows.append(dict(step=step, index=i, tag=t, context=ARMS[a].context,
                             state='done' if t in done else 'claimed' if t in claims else 'open'))
    df = pd.DataFrame(rows)
    log(df.to_string(index=False) if len(df) else 'E187: no reads planned')
    return df


# ---------------------------------------------------------------------------
# the lock

def entry_text(path: Optional[Path] = None) -> str:
    """E187's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (which changes as it runs)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E187\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E187')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def _arms_json() -> dict:
    return _js({a: asdict(s) for a, s in ARMS.items()})


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and steps are the code's."""
    if lock.get('arms') != _arms_json() or lock.get('step1') != list(STEP1) or lock.get('step2') != list(STEP2):
        raise RuntimeError("the lock's arms or steps are not the code's")


def lock_contents() -> dict:
    """The definitions the lock fixes: the entry's text, the contexts with their builds, units and saved bases (tag,
    source, lock, files' sha256 on each wiring; the wirings with none in 'missing_bases'), the screen's arms with
    their specs and profiles (as E183's committed lock holds them), the controls, E187's arms and steps, the start runs,
    the hold, part I, the bars, classes, outcomes, STATEMENTS and OPEN_POINTS, with E162's, E183's and E185's locks'
    and runners' sha256."""
    from experiments import E136_stage_population_fit as F
    E161, E162, E171, E183, E185 = _e161(), _e162(), _e171(), _e183(), _e185()
    lk183 = E183.require_lock()
    lk185 = E185.require_lock()
    lk162 = E162.require_lock()
    for g in list(GAINS) + [c for c in CONTROL_OF.values() if c not in OWN_GAINS]:
        if _js(asdict(E183.ARMS[g])) != lk183['arms'][g]:
            raise RuntimeError(f"E183's arm {g} is not its lock's")
    profiles = {}
    for n in PROFILES:
        r = lk183['profiles'][n]
        p = E183.profiles_dir() / f'{n}.csv'
        if _sha256_file(p) != r['sha256']:
            raise RuntimeError(f"E183's profiles/{n}.csv is not its lock's")
        profiles[n] = dict(sha256=r['sha256'], file=r['file'], n_glomeruli=r.get('n_glomeruli'), scores=r['scores'])
    starts = {}
    for w in _t_wirings() + (HEMIBRAIN,):
        _, run = E171.start_of(BASE, w, PANEL)
        off, on = E161.family_counts(run)
        starts[f'{BASE}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on)
    bases, missing = {}, {}
    for ctx in CONTEXTS:
        bases[ctx] = {}
        for w in context_wirings(ctx):
            run = saved_base_run(ctx, w)
            if run is None:
                missing.setdefault(ctx, []).append(w)
                bases[ctx][w] = dict(saved=False)
                continue
            info = run.info or {}
            bases[ctx][w] = dict(saved=True, arm=SAVED_BASE[ctx], tag=run.tag, source=run.source,
                                 lock_sha256=info.get('lock_sha256'), params=info.get('params'),
                                 params_off=info.get('params_off'), hold={k: (info.get('hold') or {}).get(k) for k in
                                                                         ('thr_factor', 'apl_factor', 'n_sims')},
                                 files=_files_sha(run))
    mix = g_mixing(lk185)
    gains = {g: _js(asdict(gain_spec(g))) for g in list(GAINS) + list(CONTROL_OF.values())}
    runners = {n: _sha256_file(H.HERE / 'experiments' / f'{m.EXPERIMENT}.py') for n, m in
               (('e162', E162), ('e183', E183), ('e185', E185))}
    et = entry_text()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=hashlib.sha256(et.encode()).hexdigest()),
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS), hemibrain=HEMIBRAIN), panel=PANEL, base=BASE,
        base_words=("the unrefitted family (E171's base F): each read starts from its saved megamat run on the wiring "
                    "and holds that run's own two response counts"),
        contexts=dict(
            L0=dict(words=CONTEXT_WORDS['L0'], saved_base=SAVED_BASE['L0'], coupling=L0_COUPLING,
                    coupling_value=E162.coupling_value(L0_COUPLING), tables=L0_TABLES,
                    tables_sha256=E162.HEMIBRAIN_TABLES_SHA256, wirings=list(context_wirings('L0')),
                    reader='kcq.apl_units.UnitsClawReader'),
            G=dict(words=CONTEXT_WORDS['G'], saved_base=SAVED_BASE['G'], matrix=G_MATRIX, beta=G_BETA,
                   units=[str(u) for u in lk185['units']], matrix_sha256=lk185['matrices'][G_MATRIX]['sha256'],
                   mix_sha256=E183._sha(mix.to_numpy()), coupling='none (a zero matrix)',
                   wirings=list(context_wirings('G')), reader="E185's ChannelClawReader"),
            one=dict(words=CONTEXT_WORDS[ONE], wirings=list(context_wirings(ONE)), path="E183's hold_and_run")),
        bases=bases, missing_bases=missing,
        gains=gains, control_of=CONTROL_OF, own_gains={k: list(v) for k, v in OWN_GAINS.items()},
        gain_words=GAIN_WORDS, profiles=profiles,
        arms=_arms_json(), step1=list(STEP1), step2=list(STEP2), steps=STEPS,
        n_reads=dict(step1=len(planned_reads('1')), base=len(planned_reads('base', missing_bases=missing)),
                     step2_at_most=sum(len(context_wirings(ARMS[a].context)) for a in STEP2), step3_arms_at_most=STEP3_MAX),
        starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)",
                  apl_off_check="local contexts: threshold factor 1 and the APL-off run the family's, count for count "
                                "(E162's)"),
        identity=dict(wiring=IDENTITY_WIRING, contexts=list(CONTEXTS), scores='every score 0 at every site',
                      against={c: SAVED_BASE[c] for c in CONTEXTS},
                      rule=("0 differing spike counts and responses with APL on and off against the saved base read, "
                            "and the held parameters of both conditions the saved read's")),
        bars=dict(stage=BAR_STAGE, stages=E183.STAGE_BARS, co_spread=CO_SPREAD, co_spread_matched=CO_SPREAD_MATCHED,
                  co_on=CO_ON, se_times=SE_TIMES),
        classes=CLASSES, outcomes=OUTCOMES, statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        locks=dict(e162=lk162.get('sha256'), e183=lk183['sha256'], e185=lk185['sha256'],
                   e161=_sha256_file(E161.LOCK_PATH)),
        runners=runners, time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'runners', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E187_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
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
    """The committed lock (experiments/E187_lock.json committed with no uncommitted change, unless not `check_git`, and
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
# the score (pure classes, then the score's reading of the saved runs)

def _sd(x) -> float:
    x = [float(v) for v in x if v is not None and np.isfinite(v)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else float('nan')


def context_classes(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]],
                    one_vals: Mapping[str, Mapping[str, float]], fam_vals: Mapping[str, Mapping[str, float]],
                    arm_co: Mapping[str, Mapping[str, float]], base_co: Mapping[str, Mapping[str, float]],
                    one_co: Mapping[str, Mapping[str, float]], fam_co: Mapping[str, Mapping[str, float]],
                    wirings: Optional[Sequence[str]] = None) -> dict:
    """'The local APL changes what the gain does' (pure): per wiring of `wirings` (T) the arm's change in its context
    (arm minus the context's base) minus its change under one APL (the screen's read minus the family); on megamat's
    stage error, 'differs_strength' when the mean difference's magnitude exceeds BAR_STAGE and SE_TIMES standard errors
    (the SD over the wirings over sqrt(n)); on the co-response's error, 'differs_coresponse' when the magnitude
    exceeds CO_SPREAD (record) on CO_ON wirings and CO_SPREAD_MATCHED (matched) on CO_ON wirings; 'differs' either."""
    ws = [w for w in (wirings if wirings is not None else arm_vals)
          if w in arm_vals and w in base_vals and w in one_vals and w in fam_vals]
    ch_ctx = {w: float(arm_vals[w]['stage']) - float(base_vals[w]['stage']) for w in ws}
    ch_one = {w: float(one_vals[w]['stage']) - float(fam_vals[w]['stage']) for w in ws}
    d = {w: ch_ctx[w] - ch_one[w] for w in ws}
    mean = float(np.mean(list(d.values()))) if d else float('nan')
    se = _sd(d.values()) / np.sqrt(len(d)) if len(d) > 1 else float('nan')
    st = bool(d and abs(mean) > BAR_STAGE and abs(mean) > SE_TIMES * se)
    cws = [w for w in ws if w in arm_co and w in base_co and w in one_co and w in fam_co]

    def co_d(key):
        return {w: (float(arm_co[w][key]) - float(base_co[w][key])) - (float(one_co[w][key]) - float(fam_co[w][key]))
                for w in cws}
    dr, dm = co_d('error'), co_d('matched_error')
    n_r = sum(abs(x) > CO_SPREAD for x in dr.values())
    n_m = sum(abs(x) > CO_SPREAD_MATCHED for x in dm.values())
    co = bool(n_r >= CO_ON and n_m >= CO_ON)
    return dict(wirings=ws, change_context=ch_ctx, change_one=ch_one, d_changes=d, d_change=mean, d_change_se=float(se),
                differs_strength=st, co_d_record=dr, co_d_matched=dm, co_n_record=int(n_r), co_n_matched=int(n_m),
                differs_coresponse=co, differs=bool(st or co))


def orders_of(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]],
              arm_co: Mapping[str, Mapping[str, float]], base_co: Mapping[str, Mapping[str, float]],
              t_wirings: Optional[Sequence[str]] = None, hemibrain: str = HEMIBRAIN) -> dict:
    """'The order's' in L0 (pure, E162's class on two quantities, no permuted units): the change on the hemibrain
    wiring (arm minus the context's base) outside the range of T's four changes by more than the bar, on megamat's
    stage error (BAR_STAGE) and on the co-response's |error| (CO_SPREAD, record reading); None while a value is
    missing."""
    E162 = _e162()
    ws = list(t_wirings if t_wirings is not None else _t_wirings())
    out = {}
    for q, bar, f in (('stage', BAR_STAGE, lambda v, w: float(v[w]['stage'])),
                      ('coresponse', CO_SPREAD, lambda v, w: abs(float(v[w]['error'])))):
        a, b = (arm_vals, base_vals) if q == 'stage' else (arm_co, base_co)
        if any(w not in a or w not in b for w in ws + [hemibrain]):
            out[q] = None
            continue
        h = f(a, hemibrain) - f(b, hemibrain)
        r = [f(a, w) - f(b, w) for w in ws]
        side = E162.outside_range(h, r, bar)
        out[q] = dict(hemibrain=h, t=dict(zip(ws, r)), t_min=min(r), t_max=max(r), bar=bar, outside=int(side),
                      orders=bool(side != 0), order_part=float(h - np.mean(r)), nearer=None if h == 0 else bool(h < 0))
    out['orders'] = None if any(out[q] is None for q in ('stage', 'coresponse')) else \
        bool(out['stage']['orders'] or out['coresponse']['orders'])
    return out


def outcome_letter(identity_failed: bool, rows: Sequence[Mapping]) -> dict:
    """The entry's outcome (pure), the first of (z), (a), (b), (c) that applies, over the test arms' rows (each with
    'arm', 'scored', 'moves_strength', 'costs', 'specific' (True, False or None) and 'differs'): (z) a part I failed;
    'waits on step 1' while no arm is scored; (a) an arm moves strength at no cost and is specific; else 'waits on
    step 2' while such an arm has no control read;
    (b) an arm's change differs; (c) otherwise. 'complete' when every arm is scored; 'notes' names any arm that moves
    strength at no cost but is not specific."""
    rows = [dict(r) for r in rows]
    complete = bool(rows) and all(bool(r.get('scored')) for r in rows)
    sc = [r for r in rows if r.get('scored')]

    def spec(r):
        v = r.get('specific')
        return None if v is None or (isinstance(v, float) and np.isnan(v)) else bool(v)
    free = [r for r in sc if bool(r.get('moves_strength')) and not bool(r.get('costs'))]
    a = [r['arm'] for r in free if spec(r) is True]
    wait = [r['arm'] for r in free if spec(r) is None]
    differs = [r['arm'] for r in sc if bool(r.get('differs'))]
    notes = [f"{r['arm']} moves strength at no cost and is not specific" for r in free if spec(r) is False]
    if identity_failed:
        letter = 'z'
    elif not sc:
        letter = 'waits on step 1'
    elif a:
        letter = 'a'
    elif wait:
        letter = 'waits on step 2'
    elif differs:
        letter = 'b'
    else:
        letter = 'c'
    return dict(letter=letter, words=OUTCOMES.get(letter, 'no arm is scored yet (step 1)' if letter == 'waits on step 1'
                                          else "a mover's control is not read yet (step 2)"),
                complete=complete, so_far=not complete, movers_free_specific=a, movers_waiting=wait, differs=differs,
                notes=notes)


def step2_reads(rows: Sequence[Mapping]) -> List[Tuple[str, str]]:
    """Step 2's reads (pure): for each scored test arm that moves strength or differs, its control in the same context
    on the context's wirings, and the control's read under one APL on T where the screen has none (E187's own,
    `one_apl_of`); in STEP2's order."""
    want = set()
    for r in rows:
        if not r.get('scored') or ARMS[r['arm']].role != 'test':
            continue
        if not (bool(r.get('moves_strength')) or bool(r.get('differs'))):
            continue
        spec = ARMS[r['arm']]
        ctl = arm_name(spec.context, CONTROL_OF[spec.gain])
        want |= {(ctl, w) for w in context_wirings(spec.context)}
        one = one_apl_of(CONTROL_OF[spec.gain])
        if one in ARMS:
            want |= {(one, w) for w in context_wirings(ONE)}
    return [(a, w) for a in STEP2 for w in context_wirings(ARMS[a].context) if (a, w) in want]


def step3_arms(rows: Sequence[Mapping]) -> List[str]:
    """Step 3's arms (pure): the test arms that move strength and are specific, the lowest stage error change first, at
    most STEP3_MAX."""
    c = [r for r in rows if r.get('scored') and ARMS[r['arm']].role == 'test' and bool(r.get('moves_strength'))
         and r.get('specific') is True]
    return [r['arm'] for r in sorted(c, key=lambda r: float(r['d_stage']))][:STEP3_MAX]


def arms_with_reads(done: set) -> List[str]:
    """The arms (bases aside) with at least one read done (`done`: the reads table's tags), in ARMS' order: the only ones
    the score looks up, so that it leaves no cached 'not found' for a read not made yet (`fresh`)."""
    return [a for a, s in ARMS.items() if s.role != 'base'
            and any(read_tag(a, w) in done for w in context_wirings(s.context))]


def unloaded(done: set, vals: Mapping[str, Mapping[str, Mapping]]) -> List[str]:
    """The reads done (in `done`) that the score could not load (pure): per arm with reads, T's tags when all four are
    done and its values hold none of T, and the hemibrain wiring's when done and not in its values."""
    T = _t_wirings()
    out = []
    for a in arms_with_reads(done):
        got = vals.get(a) or {}
        ws = context_wirings(ARMS[a].context)
        if all(read_tag(a, w) in done for w in T) and not all(w in got for w in T):
            out += [read_tag(a, w) for w in T if w not in got]
        out += [read_tag(a, w) for w in ws if w not in T and read_tag(a, w) in done and w not in got]
    return out


def load_variant_run(pt, claw_after: bool = False):
    """A read's run for E136's score functions (the read folders made `fresh` first), None if absent or read under
    another lock than the committed one or with other profiles."""
    from kcq import stage_readings as R
    fresh(*read_dirs())
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.wiring, pt.panel), dirs=read_dirs())
    except (FileNotFoundError, ValueError):
        return None
    lock = require_lock(check_git=False)
    info = run.info or {}
    if info.get('lock_sha256') not in _lock_chain(lock) or info.get('spec') != lock['arms'][pt.arm]:
        return None
    return run


def part_score(log=print) -> dict:
    """The classes on T against the held-out half (no simulation): megamat's stage error and each stage's per wiring
    (E136's `score_megamat`, the hemibrain wiring scored apart) and the co-response (E161's `coresponse`, both
    readings) of the family, the screen's reads under one APL, the context bases and E187's reads; per arm E183's
    `strength_classes` and `co_classes` against its context's base, `context_classes` against the screen, in L0
    `orders_of`, `specific_of` against its control in the same context; `outcome_letter`; step 2's listing
    (step2_listing.json, entries added, never rewritten) and step 3's arms. Writes score_arms.csv and score.json."""
    from experiments import E136_stage_population_fit as F0
    E161, E183, E185 = _e161(), _e183(), _e185()
    lock = require_lock(check_git=False)
    stages = F0.LOSS_STAGES
    T = list(_t_wirings())
    fam = F0.FAMILY
    one_names = sorted({g for g in list(GAINS) + list(CONTROL_OF.values()) if g not in OWN_GAINS})
    bases = {c: f'{c}-base' for c in CONTEXTS}
    every = [a for a in ARMS if ARMS[a].role != 'base']
    done = set(reads_table()['tag'].astype(str))
    mine = arms_with_reads(done)
    vals, level, common, co = {}, {}, {}, {}
    with _family_module() as F, F.paths(out=out_dir()):
        loaders = {**{n: E183.load_variant_run for n in one_names}, **{b: load_base_run for b in bases.values()},
                   **{a: load_variant_run for a in mine}}
        for n, f in loaders.items():
            F.register_variant(n, f)
        try:
            todo = [(fam, T), *[(n, T) for n in one_names], *[(bases[c], list(context_wirings(c))) for c in CONTEXTS],
                    *[(a, list(context_wirings(ARMS[a].context))) for a in mine]]
            for name, ws in todo:
                vals[name], co[name] = {}, {}
                for group in (T, [w for w in ws if w not in T]):
                    if not group:
                        continue
                    sc = F.score_megamat(name, stages, 'held', group)
                    if sc is None:
                        continue
                    vals[name].update(F.megamat_values(sc, stages, group))
                    if group == T:
                        common[name] = dict(stage=float(sc['stage_error']),
                                            **{s: float(sc[f'{s}_error']) for s in stages})
                    for w in group:
                        run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
                        c = E161.coresponse(run, E183.CO_READING, w)
                        co[name][w] = dict(error=float(c['error']), matched_error=float(c['matched_error']),
                                           value=float(c['value']))
                if all(w in vals[name] for w in T):
                    level[name] = {k: float(np.mean([vals[name][w][k] for w in T])) for k in ('stage', *stages)}
                    log(f"E187 score {name}: megamat stage error {level[name]['stage']:.4f} (mean over T; of the "
                        f"wirings' mean views {common[name]['stage']:.4f})")
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    miss = unloaded(done, vals)
    if miss:
        raise RuntimeError(f"{len(miss)} reads done in the reads table did not load: {miss[:8]}; the NFS client may still "
                           f"hold a cached 'not found' for them (atlas mounts the shared directory with acdirmax=1800 "
                           f"s), or a run file is missing: run the score again later, nothing written")
    Tv = lambda d: {w: d[w] for w in T if w in d}
    rows, by = [], {}
    for a in every:
        spec = ARMS[a]
        r = dict(arm=a, context=spec.context, gain=spec.gain, step=spec.step, role=spec.role,
                 gain_words=GAIN_WORDS[spec.gain], read=a in mine, scored=a in level)
        base = fam if spec.context == ONE else bases[spec.context]
        if a in level and base in level:
            r.update(stage_error=level[a]['stage'], stage_error_base=level[base]['stage'],
                     stage_error_common=common[a]['stage'], stage_error_common_base=common[base]['stage'],
                     **{f'{st}_error': level[a][st] for st in stages},
                     **E183.strength_classes(Tv(vals[a]), Tv(vals[base]), level[a], level[base]),
                     **E183.co_classes(Tv(co[a]), Tv(co[base])))
            one = one_apl_of(spec.gain)
            if spec.context != ONE and one in level and fam in level:
                r.update(one_apl=one, **context_classes(Tv(vals[a]), Tv(vals[base]), Tv(vals[one]), Tv(vals[fam]),
                                                        Tv(co[a]), Tv(co[base]), Tv(co[one]), Tv(co[fam]), T))
            if spec.context == 'L0':
                r['orders'] = orders_of(vals[a], vals[base], co[a], co[base], T)
        rows.append(r)
        by[a] = r
    for r in rows:
        spec = ARMS[r['arm']]
        ctl = [c for c in spec.control if by.get(c, {}).get('scored')]
        if not r.get('scored') or not ctl:
            r.update(specific=None, specific_strength=None, specific_coresponse=None, controls_read='')
            continue
        r.update(E183.specific_of(r, [by[c] for c in ctl], Tv(co[r['arm']]), [Tv(co[c]) for c in ctl]),
                 controls_read=';'.join(ctl))
    tests = [r for r in rows if r['role'] == 'test']
    idf = {c: identity_state(c, lock) for c in CONTEXTS}
    outcome = outcome_letter(any(v == 'failed' for v in idf.values()), tests)
    s2 = step2_reads(tests)
    cur = _read_json(step2_listing_path())
    have = [tuple(x) for x in (cur.get('reads') or [])]
    new = [x for x in s2 if x not in have]
    if new:
        _write_json(step2_listing_path(), dict(cur, rule=STEPS['2'], reads=[list(x) for x in have + new],
                                               writings=list(cur.get('writings') or []) + [
                                                   dict(time=_now(), host=_host(), added=[list(x) for x in new],
                                                        lock_sha256=lock['sha256'], **_commits())]))
    s3 = step3_arms(tests)
    flat = pd.DataFrame(rows)
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(x, default=_json_default) if isinstance(x, (dict, list)) else x)
    _write_csv(flat, 'score_arms.csv')
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=CLASSES, outcomes=OUTCOMES,
               identity=idf, outcome=outcome, level=level, common=common, values=vals, coresponse=co,
               arms={r['arm']: r for r in rows}, step2_reads=[list(x) for x in s2],
               step3=dict(arms=s3, rule=STEPS['3'], reads='by amendment before any of them'), **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'scored', 'stage_error', 'stage_error_base', 'd_stage', 'se', 'stages_worse', 'co_error',
                        'co_error_base', 'moves_strength', 'costs', 'specific', 'd_change', 'd_change_se',
                        'differs_strength', 'co_n_record', 'co_n_matched', 'differs') if c in flat.columns]
    log(flat[flat.scored.astype(bool)][show].to_string(index=False) if flat.scored.any() else 'E187: nothing scored')
    log(f"E187 outcome: {outcome['letter']}{' (so far)' if outcome['so_far'] else ''}; step 2's reads "
        f"{len(s2)}; step 3's arms {s3}")
    return res


# ---------------------------------------------------------------------------
# the model-output archive's table

VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'n_units', 'tables_sha256', 'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
    'wKCKC_scale', 'off_fixed_thr', 'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale',
    'off_wKCKC_scale', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor',
    'apl_factor', 'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'multipliers', 'factor_min', 'factor_max',
    'unit_potential_cv_on', 'input_sha256')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its arm (context, gain, sites, profiles, doses, signs), base, panel and wiring, the hold's
    form, the family's saved run it started from, and VARIANT_READ_COLUMNS from the tag's row of the reads. A run with
    no row in the reads is refused (no simulation)."""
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
        r = dict(tag=tag, variant=tag, arm=d.get('arm'), context=d.get('context'), gain=d.get('gain'),
                 step=d.get('step'), role=spec.get('role'), sites=row.get('sites'), profiles=row.get('profiles'),
                 doses=row.get('doses'), signs=row.get('signs'), base=BASE, panel=d.get('panel'),
                 wiring=d.get('wiring'), hold_form=d.get('hold_form'), start_run=d.get('start_run'), subdir='read',
                 model=d.get('model'), reading=d.get('reading', 'read'))
        r['kind_words'] = (f"{r['arm']} ({spec.get('description', '')}): {CONTEXT_WORDS.get(str(r['context']), '')}, on "
                           f"the {r['panel']} input, wiring {r['wiring']}, from the family's saved run {r['start_run']}, "
                           f"both response counts held at its own ({r['hold_form']}'s hold)")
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
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'read', 'score', 'list', 'variants'))
    ap.add_argument('--contexts', nargs='*', default=None, help=f'--part identity: default {CONTEXTS}')
    ap.add_argument('--step', default='1', choices=('1', '2', '3', 'base'), help='--part read: the step')
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the step's arms")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f"{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)}; bases missing {rec.get('missing_bases')} (commit "
              f"it before any read)")
    elif a.part == 'identity':
        ctxs = tuple(a.contexts) if a.contexts else CONTEXTS
        recs = {c: identity_on(c) for c in ctxs}
        if not all(r.get('exact') for r in recs.values()):
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact: "
                             f"{ {c: r.get('exact') for c, r in recs.items()} }")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.step, a.arms or None, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.part == 'variants':
        print(f'E187 variants.csv: {len(write_variants())} runs', flush=True)
    else:
        part_score()


if __name__ == '__main__':
    main()

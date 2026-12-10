#!/usr/bin/env python3
"""E176, threshold accommodation in the KCs under the stage target: a subthreshold, KC-intrinsic feedback as the bound on
sustained firing at the flies' pulses, and in place of the rise of the inhibition among KCs (experiment_priorities.md,
E176; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22; moved on Tom's word of
2026-12-10 11:24; claimed by atlas 2026-12-10 11:59; code by atlas's Opus code subagent). Reads at fixed scales on
E175's runner: no fit, no search.

The option (olfsysm cde8ac3, off by default): each KC's threshold is raised by k times a low-pass, with time constant
tau, of its own potential above rest (fit_mb_model's kc_accom_k, kc_accom_tau; the fixed-parameter simulator's
`kc_spiking`).

Definitions (the lock, experiments/E176_lock.json, committed before any read of step 1; `lock_contents`):
- the ladder (design item 2, `part_ladder`, no fly value): the family on the hemibrain's real wiring, APL off, the APL16
  input at the 2 s pulse at E82's B1_C2 point (E82's protocol, the point E175's step 0 read; E90's B5), at fixed
  parameters, k along LADDER_GRID and bisected (N_BISECT) at each time constant of TAUS; per time constant the two
  values of k at which the largest spike count halves ('h') and falls to a tenth ('t') of k = 0's (`named_k`);
- a point: (k, tau) of the ladder's six named values; an arm: a point at a base of E175's (`Spec`, `make_spec`), its
  kwargs passed through E175's runner (`simulate_read`: E139's hold of both rates at the pulse, E175's windows and
  stage readouts); step 2's arms at the family's calyx at 1000 with KC-KC at x1 and at zero, and their megamat twins at
  the 0.5 s pulse;
- the classes, on E175's functions, on T against the held-out half: "bounds the late firing" and "free" (E175's
  `bounds_late`, `is_free`, read on T's four wirings as the lock says), "improves" (E139's class, E136's `classify`, the
  arm against its base at the pulse; against the family beside), and step 2's "stands in for the rise";
- the outcomes (OUTCOMES) as the entry gives them, and OPEN_POINTS (point / chosen / why) for a planner's ruling before
  step 1's reads.

Parts (CLI `--part`):
- ladder (model runs at fixed parameters, one process): ladder.csv, ladder.json;
- lock (no simulation): experiments/E176_lock.json and results/.../lock.json, the same bytes, its content sha256 by
  E168's rule (E175's `_lock_sha`); commit the copy before the identities;
- identity: with the option off, this path returns E175's part I runs (E134's held megamat runs at 0.5 s on the eight
  wirings, E90's 2 s run) with 0 differing counts; at k = 0 an arm equals its base (the ladder's simulator at every time
  constant, and E176's read path at the APL16 input's pulse against E175's reads of the bases);
  identity_<digest[:12]>.json for the code state (`code_state`), which every lane needs;
- read (lanes, `--step 1|2 --lane <host>[-<n>] [--reverse]`): step 1's 96 reads, step 2's after the score names a
  passing point, each claimed under results/.../claims/<tag>/ as E175's are;
- score (no simulation): the classes, the gate, step 2's point and class, the outcomes (classes.json, score_*.csv);
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their state.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); the olfsysm option off by
default, on at cde8ac3; no input factor searched; no fit (a fit with accommodation would be a new proposal); only Yang's
processed products; Remy's bouton fly 2022-10-21 fly02 stays out (E134's lock); the mixtures held out (read, not
fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E176_threshold_accommodation/ (ladder.*, lock.json, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E176_threshold_accommodation/read/ and data/model_outputs/E176_threshold_accommodation/read/ (E175's
layout).

Usage (from the repository root; olfsysm at cde8ac3 or later, installed editable):
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E176_threshold_accommodation --part ladder | identity
    ./venv/bin/python -u -m experiments.E176_threshold_accommodation --part lock | score | variants | list
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E176_threshold_accommodation --part read --step 1 --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import math
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E175_flies_pulse_stages as P

EXPERIMENT = 'E176_threshold_accommodation'
SCRIPT = 'experiments/E176_threshold_accommodation.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E176_lock.json'
ENTRY = ("experiment_priorities.md item E176 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-10 11:22; moved on Tom's word of 2026-12-10 11:24; claimed by atlas 2026-12-10 11:59)")
CANONICAL_NAME = 'threshold accommodation in the KCs'
# the olfsysm build that has the option
OLFSYSM_COMMIT = 'cde8ac3'
ACCOM_KEYS: Tuple[str, str] = ('kc_accom_k', 'kc_accom_tau')

# ---------------------------------------------------------------------------
# the ladder (design item 2): no fly value enters

# the time constants (s), the entry's 50, 150 and 500 ms
TAUS: Tuple[float, ...] = (0.05, 0.15, 0.5)
# the hemibrain's real wiring, the family at E82's B1_C2 point (E90's B5), APL off, the APL16 input at the 2 s pulse
LADDER_WIRING = 'real'
LADDER_POINT = 'B1_C2'
LADDER_PULSE = 2.0
# k = 0, then quarter decades from 10^-2 up, ascending until the largest count is under a tenth of k = 0's
LADDER_GRID: Tuple[float, ...] = (0.0,) + tuple(float(10.0 ** (j / 4.0)) for j in range(-8, 13))
# geometric bisections between the grid's bracketing values (a sixty-fourth of a decade)
N_BISECT = 4
# the two values named per time constant: the largest count at most this fraction of k = 0's
TARGETS: Dict[str, float] = {'h': 0.5, 't': 0.1}
TARGET_WORDS: Dict[str, str] = {'h': 'halves', 't': 'falls to a tenth'}

# ---------------------------------------------------------------------------
# the arms

# step 1's bases (E175's BASES keys), panels and wirings
STEP1_BASES: Tuple[str, ...] = ('family', 'calyx1000')
STEP1_PANELS: Tuple[str, ...] = ('apl16', 'megamat')
# step 2: the family's calyx at the additive term 1000, KC-KC at x1 and at zero; the panels at their pulses
STEP2_BASE = 'calyx1000'
STEP2_KCKC: Tuple[str, ...] = ('x1', 'x0')
STEP2_PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the twins of step 2's arms at the model's 0.5 s pulse (megamat, E134's reading)
TWIN_PULSE = 0.5
TWIN_SUFFIX = 'p05'
# the fitted model on the held-out panels at their pulses, where E175's part P has not read it
FITTED = 'fitted'
FITTED_PANELS: Tuple[str, ...] = ('validation2', 'mixtures')


@dataclass(frozen=True)
class Spec:
    """One arm of E176: a base of E175's with the option's kwargs, read at a pulse.

    Attributes:
        name: '<base>[-kk0]-a<tau in ms><h|t>[-p05]' (no '_': tags are '<arm>_<panel>_<wiring>'), or E175's 'fitted'.
        base: a key of E175's BASES.
        k: kc_accom_k (None: the option off).
        tau: kc_accom_tau (s; None with the option off).
        target: the ladder's value it is ('h' or 't'; '' with the option off).
        kckc: 'x1' (the base's KC-KC scale) or 'x0' (KC-KC at zero).
        pulse: None (each panel's flies' pulse, E175's PULSES) or TWIN_PULSE.
    """
    name: str
    base: str
    k: Optional[float]
    tau: Optional[float]
    target: str = ''
    kckc: str = 'x1'
    pulse: Optional[float] = None

    def kwargs(self) -> Dict[str, float]:
        """The option's kwargs ({} with it off)."""
        return {} if self.k is None else accom_kws(self.k, self.tau)

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec (its kwargs passed through E175's `simulate_read`)."""
        desc = P.BASES[self.base].description
        if self.kckc == 'x0':
            desc += '; KC-KC at zero'
        if self.k is not None:
            desc += f'; threshold accommodation k {self.k:.6g}, tau {self.tau:g} s'
        if self.pulse is not None:
            desc += f'; at the {self.pulse:g} s pulse'
        return P.Arm(self.name, self.base, 'accommodation' if self.k is not None else '',
                     tuple(sorted(self.kwargs().items())), desc)

    def z(self, lock175: Mapping) -> Dict[str, float]:
        """The coordinates of its base in E175's lock, with KC-KC at zero for 'x0' (E136's kckc log factor at -inf,
        which E136's `hold_at` applies as the factor 0 on the wiring's own KC-KC scale)."""
        z = P.lock_z(lock175, self.base)
        if self.kckc == 'x0':
            z['kckc'] = -math.inf
        return z


def accom_kws(k: float, tau: float) -> Dict[str, float]:
    """fit_mb_model's kwargs of the option: kc_accom_k and kc_accom_tau, as floats."""
    k, tau = float(k), float(tau)
    if not (math.isfinite(k) and k >= 0.0) or not (math.isfinite(tau) and tau > 0.0):
        raise ValueError(f'kc_accom_k {k}, kc_accom_tau {tau}')
    return dict(kc_accom_k=k, kc_accom_tau=tau)


def point_name(tau: float, target: str) -> str:
    """'a<tau in ms><h|t>' (e.g. 'a150h')."""
    if target not in TARGETS:
        raise ValueError(f'{target=}')
    ms = float(tau) * 1000.0
    if abs(ms - round(ms)) > 1e-9:
        raise ValueError(f'{tau=} is not a whole number of ms')
    return f'a{int(round(ms))}{target}'


def make_spec(base: str, k: Optional[float] = None, tau: Optional[float] = None, target: str = '',
              kckc: str = 'x1', pulse: Optional[float] = None) -> Spec:
    """A spec with its name (`Spec`): '<base>[-kk0][-<point>][-p05]'."""
    if base not in P.BASES:
        raise ValueError(f'{base=}')
    if kckc not in STEP2_KCKC:
        raise ValueError(f'{kckc=}')
    if (k is None) != (tau is None) or (k is None) != (not target):
        raise ValueError(f'k {k}, tau {tau} and target {target!r} go together')
    if pulse is not None and float(pulse) != TWIN_PULSE:
        raise ValueError(f'{pulse=}')
    parts = [base] + (['kk0'] if kckc == 'x0' else []) + ([point_name(tau, target)] if k is not None else []) \
        + ([TWIN_SUFFIX] if pulse is not None else [])
    name = '-'.join(parts)
    if '_' in name:
        raise ValueError(name)
    return Spec(name, base, None if k is None else float(k), None if tau is None else float(tau), target, kckc,
                None if pulse is None else float(pulse))


# ---------------------------------------------------------------------------
# the classes, the gates and the outcomes (the entry's)

# step 1's classes on T's four wirings (E175's rulings, 'e176'): "bounds the late firing" by the mean over the four and
# the largest count over them, beside the count of wirings (3 of 4, E175's MOVE_MIN_WIRINGS_T); "free" by E175's
# `is_free` on T; the level is E175's lock's
BOUND_MIN_WIRINGS_T = 3
# step 2's "stands in for the rise": megamat's stage error within this of the fitted model's at the pulse
STANDS_IN_BAR = 0.020
OUTCOMES: Dict[str, str] = {
    'z': 'An identity or a hold fails (1 in 20). It stops.',
    'a': ('It bounds the late firing and is free (1 in 3). A third candidate bound: it goes to Tom and Yang with '
          "E175's outcome (e), for the base's bound."),
    'b': ("It improves megamat at the flies' pulse (1 in 10). A candidate, read as a population of model flies and "
          "through the flies' sampling."),
    'c': ('It stands in for the rise (1 in 8). The second inhibition has a carrier inside the KC. It goes to Tom and '
          'Yang.'),
    'd': ('It bounds only at a cost, or not at all (2 in 5). Subthreshold dynamics at the soma close with the '
          'spike-triggered ones.'),
}
OPEN_POINTS: Tuple[Dict[str, str], ...] = ()

# ---------------------------------------------------------------------------
# paths


def out_dir() -> Path:
    """<shared>/results/E176_threshold_accommodation/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E176_threshold_accommodation/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E176_threshold_accommodation/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def mem_available_gb() -> float:
    """The host's available memory now (GB, /proc/meminfo's MemAvailable; inf where it cannot be read)."""
    try:
        for line in Path('/proc/meminfo').read_text().splitlines():
            if line.startswith('MemAvailable:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('inf')


# a simulation is not started with less available memory than this (GB; atlas is shared with meshing jobs)
MIN_AVAILABLE_GB = 8.0


def check_memory(min_gb: float = MIN_AVAILABLE_GB) -> None:
    """MemoryError where the host's available memory is under `min_gb` (before a simulation)."""
    a = mem_available_gb()
    if a < float(min_gb):
        raise MemoryError(f'{a:.1f} GB available, under {min_gb} GB: stopped before the next simulation')


# ---------------------------------------------------------------------------
# the ladder


def ladder_simulator():
    """E82's B1_C2 point as a fixed-parameter simulator at the 2 s pulse (E175's `identity_e90` build: E83's
    `build_simulator` on the real wiring with E82's breadth at 2 s, whose sha256 must be the point's). Returns
    (simulate, b5, info) with b5 E90's `b5_spec()` (its 'params' and 'params_off') and info E83's."""
    from experiments import E80_pulse as E80P
    from experiments import E82_protocol_runs as E82R
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E90_model_stages as E90
    b = E90.b5_spec()
    spec = b['spec']
    if float(spec['pulse']) != LADDER_PULSE or E80P.timing_kws(LADDER_PULSE) != P.timing_kws(LADDER_PULSE):
        raise RuntimeError(f"E82's {LADDER_POINT} pulse {spec['pulse']} is not the ladder's {LADDER_PULSE}")
    m = E82R.model_parts('C2')
    if m['kc']:
        raise RuntimeError(f"E82's C2 has KC spiking kwargs {m['kc']}: the ladder's family has none")
    breadth = E82R.point_breadth(spec, m)
    if E80P._sha(breadth.to_numpy()) != b['rec']['breadth_sha256']:
        raise RuntimeError(f"the breadth at {LADDER_PULSE} s is not E82's {LADDER_POINT}'s")
    sim, info = E83.build_simulator(LADDER_WIRING, breadth=breadth, params=dict(b['params']),
                                    extra_kws=dict(P.timing_kws(LADDER_PULSE)))
    return sim, b, info


def ladder_row(sim, params: Mapping[str, float], k: Optional[float], tau: Optional[float],
               condition: str = 'off') -> Tuple[dict, pd.DataFrame, pd.DataFrame]:
    """One simulation of the ladder at (k, tau) (k None: the option unset): E175's `spike_summary` of its spike counts,
    responses and spike times at the 2 s pulse (the largest count, the late share, the rate), with the seconds.
    Returns (row, responses, spike counts)."""
    check_memory()
    t0 = time.time()
    kws = {} if k is None else dict(kc_spiking=accom_kws(k, tau))
    r, s, sp = sim(dict(params), spike_times=True, **kws)
    row = dict(condition=condition, option='unset' if k is None else 'set', k=np.nan if k is None else float(k),
               tau=np.nan if tau is None else float(tau), **P.spike_summary(s, r, sp, LADDER_PULSE),
               seconds=round(time.time() - t0, 1), time=P._now())
    del sp
    return row, r, s


def _tau_rows(rows: pd.DataFrame) -> pd.DataFrame:
    """One time constant's rows with k set, by k ascending (the last row of a k repeated)."""
    x = rows[rows['option'] == 'set'] if 'option' in rows else rows
    return x.drop_duplicates('k', keep='last').sort_values('k').reset_index(drop=True)


def named_k(rows: pd.DataFrame, level: float) -> Optional[float]:
    """The smallest k among the ladder's rows of one time constant whose largest count is at most `level`, with every
    larger k's at most `level` too (None if none is)."""
    x = _tau_rows(rows)
    named = None
    for k, c in zip(x['k'].to_numpy(dtype=float)[::-1], x['max_count'].to_numpy(dtype=float)[::-1]):
        if c > level:
            break
        named = float(k)
    return named


def bracket(rows: pd.DataFrame, level: float) -> Optional[Tuple[float, float]]:
    """The two consecutive k of the rows (one time constant) between which the largest count first falls to `level`
    and stays there: (the largest k above `level`, the smallest k at or under it above that); None if not bracketed."""
    named = named_k(rows, level)
    if named is None:
        return None
    ks = _tau_rows(rows)['k'].to_numpy(dtype=float)
    below = ks[ks < named]
    if not len(below):
        return None
    return float(below.max()), named


def _ladder_done(x: pd.DataFrame, level_t: float) -> bool:
    """The grid's stop: the last two k > 0 at or under the tenth's level."""
    x = _tau_rows(x)
    x = x[x['k'] > 0]
    return len(x) >= 2 and bool((x['max_count'].to_numpy(dtype=float)[-2:] <= level_t).all())


def part_ladder(log=print) -> dict:
    """The ladder (no fly value): the option unset and k = 0 at every time constant (which must equal E82's saved
    B1_C2 counts), the grid ascending until the largest count is at most a tenth of k = 0's, then N_BISECT geometric
    bisections around each target; ladder.csv (every simulation), ladder.json (per time constant the named values,
    the identities, the point and the provenance)."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    if not has_option():
        raise RuntimeError(f'the installed olfsysm has no threshold accommodation (needs {OLFSYSM_COMMIT} or later)')
    t0 = time.time()
    csv = out_dir() / 'ladder.csv'
    sim, b, info = ladder_simulator()
    off = dict(b['params_off'])
    saved, _, saved_files = P.load_e82_point(LADDER_POINT)
    rows: List[dict] = []

    def keep(row: dict) -> dict:
        rows.append(row)
        P._put(csv, lambda q: pd.DataFrame(rows).to_csv(q, index=False))
        log(f"E176 ladder {row['condition']} k {row['k']:.6g} tau {row['tau']:.6g}: largest count {row['max_count']}, "
            f"late share {row['late_share']:.4f}, rate {row['rate']:.4f} ({row['seconds']:.0f} s, "
            f"{mem_available_gb():.1f} GB available)")
        return row

    row, r0, s0 = ladder_row(sim, off, None, None)
    ident = dict(unset_vs_e82_counts=B._differ(R._abbrev(s0), R._abbrev(saved['off'][1])),
                 unset_vs_e82_responses=B._differ(R._abbrev(r0), R._abbrev(saved['off'][0])))
    keep(dict(row, differ_from_unset=0, differ_from_e82=ident['unset_vs_e82_counts']))
    if ident['unset_vs_e82_counts'] or ident['unset_vs_e82_responses']:
        raise RuntimeError(f"the ladder's simulator with the option unset is not E82's {LADDER_POINT}: {ident}")
    k0_max = int(row['max_count'])
    levels = {t: TARGETS[t] * k0_max for t in TARGETS}
    named: Dict[str, dict] = {}
    for tau in TAUS:
        for k in LADDER_GRID:
            row, _, s = ladder_row(sim, off, k, tau)
            if k == 0.0:
                d = B._differ(R._abbrev(s), R._abbrev(s0))
                row['differ_from_unset'] = d
                ident[f'k0_tau{tau:g}_vs_unset_counts'] = d
                if d:
                    keep(row)
                    raise RuntimeError(f'k = 0 at tau {tau:g} differs from the option unset in {d} counts')
            keep(dict(row))
            del s
            if k > 0.0 and _ladder_done(pd.DataFrame([r for r in rows if r['tau'] == tau]), levels['t']):
                break
        for t, level in levels.items():
            for _ in range(N_BISECT):
                br = bracket(pd.DataFrame([r for r in rows if r['tau'] == tau]), level)
                if br is None:
                    break
                lo, hi = br
                if lo <= 0.0:
                    break
                keep(ladder_row(sim, off, float(np.sqrt(lo * hi)), tau)[0])
        x = pd.DataFrame([r for r in rows if r['tau'] == tau])
        named[f'{tau:g}'] = {t: dict(k=named_k(x, level), level=level, bracket=bracket(x, level),
                                     words=TARGET_WORDS[t]) for t, level in levels.items()}
        for t, v in named[f'{tau:g}'].items():
            if v['k'] is not None:
                rr = _tau_rows(x).set_index('k').loc[v['k']]
                v.update(max_count=int(rr['max_count']), late_share=float(rr['late_share']), rate=float(rr['rate']))
        log(f"E176 ladder tau {tau:g}: named {named[f'{tau:g}']}")
    gc.collect()
    rec = dict(experiment=EXPERIMENT, part='ladder', script=SCRIPT, point=LADDER_POINT, wiring=LADDER_WIRING,
               pulse=LADDER_PULSE, timing=P.timing_kws(LADDER_PULSE), condition='APL off (E82\'s params_off)',
               params_off=off, params=dict(b['params']), grid=list(LADDER_GRID), n_bisect=N_BISECT,
               targets=dict(TARGETS), k0_max_count=k0_max, levels=levels, named=named, identities=ident,
               exact=bool(all(v == 0 for v in ident.values())), n_simulations=len(rows),
               e82_files=saved_files, input_sha256=frame_sha256(info['orn']), model_kws=info['kws'],
               csv='ladder.csv', csv_sha256=P._sha256_file(csv), seconds=round(time.time() - t0, 1),
               provenance=H.model_provenance(orn_deltas=info['orn']), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'ladder.json', rec)
    log(f"E176 ladder: {len(rows)} simulations, {time.time() - t0:.0f} s; ladder.json written")
    return rec


def has_option() -> bool:
    """Whether the installed olfsysm has threshold accommodation (cde8ac3 or later)."""
    import olfsysm as osm
    return hasattr(osm.ModelParams().kc, 'accom_k')


# ---------------------------------------------------------------------------
# the specs of the steps and the reads


def ladder_points(ladder: Mapping) -> List[Tuple[float, float, str]]:
    """The six named (k, tau, target) of the ladder's record, in TAUS' order, 'h' then 't'."""
    raise NotImplementedError


def step1_specs(lock: Mapping) -> List[Spec]:
    """Step 1's twelve arms: each named point at each of STEP1_BASES."""
    raise NotImplementedError


def step2_specs(point: Tuple[float, float, str]) -> List[Spec]:
    """Step 2's arms for the passing point: STEP2_BASE with KC-KC at x1 and at zero at the flies' pulses, and their
    megamat twins at TWIN_PULSE."""
    raise NotImplementedError


def planned_reads(step: str, lock: Mapping, point: Optional[Tuple[float, float, str]] = None,
                  fitted_done: Sequence[str] = ()) -> List[Tuple[Spec, 'P.ReadPt']]:
    """A step's reads in a forward lane's order. Step 1: per point, per base, per panel (STEP1_PANELS), T's wirings
    (96). Step 2 (`point`): the two arms on STEP2_PANELS on the eight wirings, T first, their megamat twins, and the
    fitted model on FITTED_PANELS where E175 has not read it (`fitted_done`: those tags)."""
    raise NotImplementedError


def read(spec: Spec, pt: 'P.ReadPt', lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's (None if done or claimed elsewhere; released
    on failure): E175's `simulate_read` of the spec's arm at its pulse (a twin at TWIN_PULSE with E134's reading),
    then E175's `save_read`."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock


def lock_contents(log=print) -> dict:
    """The lock: the ladder's named values per time constant with its files' sha256, the definitions, the arms, the
    classes, the gates and the outcomes, the read list of steps 1 and 2, the inputs' sha256, olfsysm's commit,
    OPEN_POINTS; 'sha256' of its contents by E168's rule."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E176_lock.json, the same bytes); refuses a different
    existing lock, or any read or score before it."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (its copy committed with no change, the same bytes as the shared copy, its sha256 its
    contents'; with `check` the code's constants the lock's)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the identities


def code_state() -> dict:
    """The state of the code a read runs (E175's `code_state` on CODE_FILES and olfsysm's build)."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """The identities under the committed lock, for the code as it stands: (a) the option off, E134's held megamat
    runs at 0.5 s on the eight wirings and E90's 2 s run, 0 differing counts; (b) k = 0 equals its base, in the
    ladder's simulator at every time constant and through the read path at the APL16 input's pulse against E175's
    reads of both bases. identity_<digest[:12]>.csv and .json."""
    raise NotImplementedError


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """The identity record of the code state, complete and exact (PermissionError / RuntimeError otherwise)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lanes


def part_lane(step: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = P.DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a step's reads (`planned_reads`; step 2's point from the score's classes.json), under the committed
    lock with the identity record of the code it runs; exits with E175's EXIT_RESTART after a read once its memory
    passes `max_rss_gb`. Returns the number of reads made."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the score


def step1_point_classes(arm_v, base_v, fam_v, spreads, stages, flags_arm, flags_base, flags_fam, arm_rows, base_rows,
                        level: float, status: Tuple[str, List[str]], F=None, guard=None) -> dict:
    """One step-1 arm's classes on T: 'bounds_late' (E175's `bounds_late`), 'free' (E175's `is_free`), 'improves'
    (E136's `classify` against its base at the pulse; against the family beside) and 'passes' (bounds and free, or
    improves); or the status where a read is missing or a hold fails."""
    raise NotImplementedError


def passing_point(classes: Mapping[str, Mapping], specs: Sequence[Spec]) -> Optional[dict]:
    """Step 2's point: among the points that pass at STEP2_BASE, the one with the lowest megamat stage error at the
    pulse on T against the held-out half; else the same at the family; None where none passes."""
    raise NotImplementedError


def stands_in(arm_v, fit_v, arm_panels, fit_panels, panel_spreads, wirings: Sequence[str]) -> dict:
    """Step 2's "stands in for the rise" for one arm: megamat's stage error at the pulse on T against the held-out half
    not above the fitted model's by more than STANDS_IN_BAR, and no held-out panel worse than the fitted model's by
    more than its spread (E136's `compare`)."""
    raise NotImplementedError


def outcome_letters(identity_exact: bool, holds_fail: bool, step1: Mapping, step2: Optional[Mapping]) -> dict:
    """The outcomes: (z) where an identity or a hold fails; else (a), (b) and (c) where they apply, (d) where no point
    of step 1 passes; None while a class is unread."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The score under the committed lock with the identity record of every code state among the reads: the arms
    registered with E136's score functions beside E175's reads of the bases, the classes, the gate, step 2's point and
    class, the outcomes (classes.json, score_megamat.csv, score_apl16.csv, score_panels.csv)."""
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv for the model-output archive's params.csv (E175's columns with the option's)."""
    raise NotImplementedError


def part_list(log=print) -> None:
    """Prints every planned read with its tag and whether it is done or claimed."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('ladder', 'lock', 'identity', 'read', 'score', 'variants', 'list'))
    ap.add_argument('--step', choices=('1', '2'), help='the reads of step 1 or step 2')
    ap.add_argument('--lane', help="a lane's name: '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the step's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=P.DEFAULT_MAX_RSS_GB,
                    help=f'exit {P.EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'ladder':
        part_ladder()
    else:
        raise NotImplementedError(a.part)


if __name__ == '__main__':
    main()

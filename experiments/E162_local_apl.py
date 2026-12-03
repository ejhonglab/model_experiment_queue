#!/usr/bin/env python3
"""E162, a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the
coupling between units, on the hemibrain wiring against re-drawn wirings without spatial order (experiment_priorities.md,
E162; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37; moved on Tom's request of
2026-12-03 about 11:33, relayed by hal at 11:35; claimed by hal 2026-12-03 12:06; code by hal's Opus code subagent,
claude-opus-5-5). No fit, no search, no gate adopted, no setting chosen.

"The family", the classes as scored, the bar and the wirings S and T as in E136 and E139; the readings as in E134. A
read is E136's `read_at` of an arm that is the unrefitted family (z = 0, each wiring at its held megamat point) with APL
split into units (`unit_arm`, registered with E136's `extra_arms`), both rates held again at each panel's operating
point (E136's `read_targets`) as E139's settings were (E77's `hold_rates`: the threshold with APL off, then the APL->KC
scale with KC->APL and bouton->APL tied, APL->bouton kept), as viki's planner ruled for E160 to E163 at 12:55
(notes/E161_rulings.md, point 1; the entry's E71 form is not read). The bar is megamat's spreads as E136 scored them
(against its held-out half of the flies), with the spreads against all flies beside (point 3).

The units (kcq/apl_units.py): E83's builder with model kwarg 'apl_unit_coupling' builds the family through pyolfsysm's
own units path (pyolfsysm computes each claw's and bouton's shares of the units from Pratyush's hemibrain tables only
when it builds the APL weights itself) and then sets the family's four unscaled APL weights in the simulator in place
(the breadth-weighted APL->KC weights and the normalized KC->APL, APL->bouton and bouton->APL ones), so that the units
change nothing but the split; kcq.apl_units.TABLES_KW names other unit tables (part P's permuted ones; 'equal2' for the
identity). The claws are read with each claw's own inhibition from the units' potentials, which are integrated again
from the run's bouton rates and checked against olfsysm's mean (`kcq.apl_units.UnitsClawReader`); the potentials' means
over the stage windows are saved beside each read (odor x unit, E79's form).

Definitions (the entry's; fixed in the lock, experiments/E162_lock.json, before any coupling is read):
- a unit: one spatial region of the hemibrain's APL arbor in the calyx (Pratyush's segmentation, 2025-12-05,
  pyolfsysm's `load_apl_unit_distances`); each claw's and each bouton's APL synapses are shared among the units by
  where they lie (pyolfsysm's `connectome_APL_weights(apl_units=True)`); each unit has its own potential (olfsysm's
  `n_apl_units`, `apl_unit_coupling`; olfsysm.cpp `sim_KC_layer`);
- the coupling: pyolfsysm's `apl_unit_coupling` (conductance between neighbouring units of the arbor's minimum spanning
  tree at the median nearest-unit path distance, over each unit's leak); five values, COUPLINGS: 0, 0.3, 1, 3 and the
  largest the time step allows (`max_coupling`);
- the base: the unrefitted family with its single APL, on the same wiring;
- the hemibrain wiring ('real'): a claw and the bouton it wraps lie in one place, so they share units;
- the re-drawn wirings (the control): P3, P4, M2, M3; a claw keeps its place, its claw index and its APL synapses (and
  so its unit shares) and takes another bouton (pyolfsysm's `shuffle_wPNKC` moves only which column holds each claw's
  1), so the units no longer tie a claw to its own bouton;
- units permuted (a second control): on the hemibrain wiring, the claws' unit shares permuted among claws of one KC
  type, and the boutons' among boutons, two draws (PERM_SEEDS), at the couplings 0 and 1 (`kcq.apl_units.permuted`);
- a read, a value and a change: as in E161: one coupling on one wiring over megamat's five stages and the held-out
  somata; a change is against the base on the same wiring and flies;
- the order's part: the change on the hemibrain wiring minus the mean change on the four re-drawn wirings.

Parts (CLI `--part`):
- lock: the definitions above, written before any coupling is read (`write_lock`; commit experiments/E162_lock.json);
- check: part I's builder check (`builder_check`: the planner's questions (a) to (e), answered from the code with file
  and line evidence, and the numbers they rest on);
- identity: part I's identity (`part_identity`): the family through this path without units returns its saved megamat
  (E134's megamat_held) and APL16 (E90's part B) runs with 0 differing counts; the units with every synapse shared
  equally by two units return the same; the units' claws and potentials as read equal olfsysm's own on two odors;
- read: part U (the five couplings on the hemibrain wiring and the four re-drawn ones, 25 reads per panel) and part P
  (the permuted units, 4 reads per panel), lanes and claims as E136's;
- score: part S, after the reads (the megamat stage error with every stage and view, the held-out somata, the
  co-response and the zones as E160 gives them, the bands and the APL-effect statistics; beside, how much of the model's
  APL map is one pattern shared by all odors, `apl_map_shared`).

Outputs: results/E162_local_apl/ in the shared directory (lock.json, builder_check.json, identity.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, unit_potentials/<tag>.parquet); runs in
outputs/E162_local_apl/read/ and the archive's data/model_outputs/E162_local_apl/read/ (E134's step-3 layout, with
<tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E162_local_apl --part lock      # then commit experiments/E162_lock.json
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part check        # then --part identity
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part read --set U --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import re
import socket
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from kcq import apl_units as AU
from kcq.apl_units import UnitTables, equal_shares, permuted, summed_weights  # noqa: F401 (the interface)

EXPERIMENT = 'E162_local_apl'
SCRIPT = 'experiments/E162_local_apl.py'
LOCK_COPY = H.HERE / 'experiments' / 'E162_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
# the five couplings (names; 'max' is `max_coupling()`)
COUPLINGS: Tuple[str, ...] = ('0', '0.3', '1', '3', 'max')
# part U's wirings: the hemibrain wiring and the four re-drawn ones (E136's T)
U_WIRINGS: Tuple[str, ...] = ('real', 'P3', 'P4', 'M2', 'M3')
# part P: two draws of the permuted unit tables, at two couplings, on the hemibrain wiring
PERM_SEEDS: Tuple[int, ...] = (1, 2)
PERM_COUPLINGS: Tuple[str, ...] = ('0', '1')
# the unit tables: the hemibrain's, or permuted with a seed of PERM_SEEDS ('perm<seed>')
TABLES: Tuple[str, ...] = ('hemibrain',) + tuple(f'perm{s}' for s in PERM_SEEDS)
# the identity's units: every synapse shared equally by two units, at this coupling (any coupling gives the single APL)
IDENTITY_TABLES = 'equal2'
IDENTITY_COUPLING = 1.0
# the claw and potential identity's odors (two, as E136's claw_identity: olfsysm records all dynamics for them)
CLAW_IDENTITY_ODORS: Tuple[str, ...] = ('eb', '1-8ol')
# the builder check's re-drawn wiring (its unit tables against the hemibrain wiring's)
CHECK_REDRAWN = 'P3'


# ---------------------------------------------------------------------------
# paths and small helpers

def out_dir() -> Path:
    """<shared>/results/E162_local_apl/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E162_local_apl/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E162_local_apl/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    return [local_dir('read'), archive_dir() / 'read']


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


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _where(path: Path, pattern: str) -> str:
    """'<path from ~/src>:<line>' of the first line of `path` matching the regex `pattern` (file and line evidence
    for the builder check, found at run time so that it names the code as it stands)."""
    rx = re.compile(pattern)
    for i, line in enumerate(Path(path).read_text().splitlines(), 1):
        if rx.search(line):
            return f'{Path(path).resolve().relative_to(H.HERE.parent.resolve())}:{i}'
    raise RuntimeError(f'{pattern!r} not found in {path}')


def _olfsysm_dir() -> Path:
    """The olfsysm checkout pyolfsysm is installed from (editable)."""
    import pyolfsysm
    return Path(pyolfsysm.__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# the couplings and the arms

def max_coupling() -> float:
    """The largest `apl_unit_coupling` the time step allows: pyolfsysm's `max_apl_unit_coupling` (olfsysm's condition
    time_dt / apl_taum * (1 + the largest total coupling of a unit) <= 1, olfsysm.cpp `check_apl_units`) at olfsysm's
    time step and APL time constant (the family's: E10's base kwargs set neither), checked here to satisfy that
    condition with pyolfsysm's own coupling matrix (and in `builder_check` to run in olfsysm)."""
    import olfsysm as osm
    from pyolfsysm.mb_model import get_apl_unit_coupling, load_apl_unit_distances, max_apl_unit_coupling
    d = load_apl_unit_distances()
    m = float(max_apl_unit_coupling(dists=d))
    mp = osm.ModelParams()
    step = mp.time_dt / mp.kc.apl_taum * (1 + get_apl_unit_coupling(m, dists=d).to_numpy().sum(axis=1).max())
    if step > 1:
        raise RuntimeError(f'the largest coupling {m!r} gives a step of {step!r} > 1')
    return m


def coupling_value(name: str) -> float:
    """A coupling's value from its name in COUPLINGS ('max' is `max_coupling()`)."""
    if name not in COUPLINGS:
        raise ValueError(f'coupling {name!r} not in {COUPLINGS}')
    return max_coupling() if name == 'max' else float(name)


def arm_name(coupling: str, tables: str = 'hemibrain') -> str:
    """'U<coupling>' for the hemibrain's units, 'U<coupling>_<tables>' for others (e.g. 'U0.3', 'U1_perm2')."""
    if coupling not in COUPLINGS or tables not in TABLES:
        raise ValueError(f'{coupling=} {tables=}')
    return f'U{coupling}' if tables == 'hemibrain' else f'U{coupling}_{tables}'


def unit_arm(coupling: str, tables: str = 'hemibrain'):
    """The E136 `Arm` of a coupling and tables: the unrefitted family (no searched coordinate; read at z = 0) with
    model kwargs apl_unit_coupling and the tables' name (kcq.apl_units.TABLES_KW), which E83's builder takes."""
    from experiments import E136_stage_population_fit as F
    c = coupling_value(coupling)
    return F.Arm(arm_name(coupling, tables),
                 f"the family with APL as the hemibrain's units, coupling {coupling} ({c:.6g}), tables {tables}", (),
                 {'apl_unit_coupling': c, AU.TABLES_KW: tables})


def read_tag(coupling: str, tables: str, panel: str, wiring: str) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'U0.3_megamat_P3', 'U1_perm2_apl16_real'."""
    from experiments import E136_stage_population_fit as F
    if panel not in F.READ_PANELS:
        raise ValueError(f'{panel=}')
    return f'{arm_name(coupling, tables)}_{panel}_{wiring}'


def planned_reads(part: str = 'U') -> List[Tuple[str, str, str, str]]:
    """(coupling, tables, panel, wiring) of part U (the five couplings on U_WIRINGS: 25 per panel) or part P (the
    permuted tables at PERM_COUPLINGS on the hemibrain wiring: 4 per panel), in a forward lane's order: per coupling
    (and tables), per panel (E136's READ_PANELS, megamat first), the wirings."""
    from experiments import E136_stage_population_fit as F
    if part == 'U':
        return [(c, 'hemibrain', p, w) for c in COUPLINGS for p in F.READ_PANELS for w in U_WIRINGS]
    if part == 'P':
        return [(c, f'perm{s}', p, 'real') for s in PERM_SEEDS for c in PERM_COUPLINGS for p in F.READ_PANELS]
    raise ValueError(f'{part=}')


# ---------------------------------------------------------------------------
# the lock

def lock_contents() -> dict:
    """The definitions the lock fixes (`write_lock`)."""
    import olfsysm as osm
    from pyolfsysm.mb_model import apl_unit_distances_path, load_apl_unit_distances
    from experiments import E136_stage_population_fit as F
    mp = osm.ModelParams()
    d = load_apl_unit_distances()
    return dict(
        experiment=EXPERIMENT, planner=PLANNER, script=SCRIPT,
        family="C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83)",
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS), U=list(U_WIRINGS), hemibrain='real',
                     redrawn=[w for w in U_WIRINGS if w != 'real']),
        couplings={c: coupling_value(c) for c in COUPLINGS},
        coupling_definition=("pyolfsysm's get_apl_unit_coupling(c): neighbours on the minimum spanning tree of the "
                             "arbor's path distances between units, conductance c * d_ref / d(u, v) over each unit's "
                             "leak, d_ref the median nearest-unit path distance; 'max' is max_apl_unit_coupling(), the "
                             "largest with time_dt / apl_taum * (1 + largest total coupling of a unit) <= 1"),
        time_dt=float(mp.time_dt), apl_taum=float(mp.kc.apl_taum), n_units=int(len(d)),
        unit_distances=dict(file=Path(apl_unit_distances_path).name,
                            sha256=hashlib.sha256(Path(apl_unit_distances_path).read_bytes()).hexdigest()),
        unit=("one spatial region of the hemibrain's APL arbor in the calyx (Pratyush's segmentation, 2025-12-05); each "
              "claw's and bouton's APL synapses shared among the units by where they lie (pyolfsysm's "
              "connectome_APL_weights(apl_units=True)); each unit its own potential (olfsysm n_apl_units)"),
        weights=("the family's: the breadth-weighted APL->KC weights and the normalized KC->APL, APL->bouton and "
                 "bouton->APL weights (E83's build_simulator), set in place on the units simulator "
                 "(kcq.apl_units.units_simulator)"),
        base="the unrefitted family with its single APL, on the same wiring (E136's FAMILY reads)",
        redrawn=("P3, P4, M2, M3: a claw keeps its place, its claw index and its APL synapses (and so its unit shares) "
                 "and takes another bouton (shuffle_wPNKC moves only which column holds each claw's 1)"),
        permuted=dict(seeds=list(PERM_SEEDS), couplings=list(PERM_COUPLINGS), wiring='real',
                      rule=("the claws' unit shares (APL->claw and claw->APL rows together) permuted among claws of one "
                            "KC type, the boutons' (both rows together) among boutons, numpy default_rng(seed); rows "
                            "move only among rows with shares on the same sides, so every claw's and bouton's summed "
                            "weight is kept (kcq.apl_units.permuted)")),
        panels=list(F.READ_PANELS),
        reads=dict(U=len(planned_reads('U')), P=len(planned_reads('P')),
                   definition=("one coupling (and tables) on one wiring and one panel: E136's read_at of the arm at "
                               "z = 0, held by `hold`, as E139's settings were read; 'a read' of the entry is the four "
                               "panels")),
        hold=dict(
            form='E139',
            definition=("E136's hold_at (E77's hold_rates on E83's simulator): from the wiring's held megamat point "
                        "(E136's start_params), the somatic threshold bisected with APL off, then one factor on the "
                        "APL->KC scale with KC->APL and bouton->APL tied (brackets 0.1 to 10 from the read's start), "
                        "to E136's read_targets; APL->bouton and KC-KC stay the family's"),
            fails=("E139's rule: a read whose hold ends at a bracket's bound or whose response rate is more than E136's "
                   f"HOLD_TOL ({F.HOLD_TOL}, relative) from its target; such a read gets no class"),
            ruling=("viki's planner, 2026-12-03 12:55 (notes/E161_rulings.md, point 1): E160 to E163 hold as E139's "
                    "settings were held; the entry's E71 form is not read")),
        claws=("read with each claw's own inhibition from the units' potentials, integrated again from the run's bouton "
               "rates and checked against olfsysm's mean over units to 1e-9 (kcq.apl_units.UnitsClawReader)"),
        change="against the base on the same wiring and flies",
        order_part="the change on the hemibrain wiring minus the mean change on the four re-drawn wirings",
        classes=dict(
            gate=("as scored in E139, over the five wirings together; a coupling whose rates cannot be held on a wiring "
                  "gets no class there"),
            nothing=("every coupling within the bar on the megamat stage error, and within the family's spread on the "
                     "co-response, on every wiring"),
            does_something="a coupling moves either beyond that on four of the five wirings",
            the_orders=("the change on the hemibrain wiring lies outside the range of the four re-drawn wirings' "
                        "changes, by more than the bar, and the permuted units do not show it"),
            outcomes="the first of (z), (a), (d), (b), (c) that applies, as the entry gives them"),
        bar=dict(
            bar=("megamat's spreads as E136 scored them: the SD over the family's eight wirings against E136's held-out "
                 "half of the flies, on the measure and in rule 3's guard; the held-out panels' spreads as E139 scores "
                 "them"),
            beside=("the same spreads against all flies, with the classes under them; a class that differs between "
                    "the two is a near-tie (rule 5)"),
            ruling="viki's planner, 2026-12-03 12:55 (notes/E161_rulings.md, point 3)"),
        measure="strength by odor (E139's, E136's MEASURES['strength']); every view beside",
        co_response=("as E160's lock fixes it, through E160's run_coresponse(run, reading, wiring); the zones as "
                     "E160's part Z gives them; before E160's lock it refuses (PermissionError) and the score records "
                     "'waiting on E160' (notes/E161_rulings.md, point 10)"),
        time=_now(), host=_host())


def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(body, sort_keys=True, default=_json_default).encode()).hexdigest()


def write_lock() -> dict:
    """The definitions (`lock_contents`) with their sha256, written to experiments/E162_lock.json and
    results/E162_local_apl/lock.json before any coupling is read; commit the first. RuntimeError if a read exists."""
    if len(reads_table()):
        raise RuntimeError('reads exist: the lock is written before any coupling is read')
    rec = lock_contents()
    rec['sha256'] = _lock_sha(rec)
    LOCK_COPY.write_text(json.dumps(rec, indent=1, default=_json_default) + '\n')
    _write_json(out_dir() / 'lock.json', rec)
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock: RuntimeError if absent, if its sha256 does not match its contents, if its couplings are not
    `coupling_value`'s now, or (with `check_git`) if it is not committed as it stands."""
    if not LOCK_COPY.exists():
        raise RuntimeError(f'{LOCK_COPY} is not written (--part lock, then commit it)')
    rec = json.loads(LOCK_COPY.read_text())
    if rec.get('sha256') != _lock_sha(rec):
        raise RuntimeError(f'{LOCK_COPY}: its sha256 does not match its contents')
    if {c: float(v) for c, v in rec['couplings'].items()} != {c: coupling_value(c) for c in COUPLINGS}:
        raise RuntimeError(f"the lock's couplings {rec['couplings']} are not the code's")
    if check_git:
        rel = LOCK_COPY.relative_to(H.HERE)
        tracked = subprocess.run(['git', '-C', str(H.HERE), 'ls-files', '--error-unmatch', str(rel)],
                                 capture_output=True).returncode == 0
        clean = subprocess.run(['git', '-C', str(H.HERE), 'diff', '--quiet', 'HEAD', '--', str(rel)],
                               capture_output=True).returncode == 0
        if not (tracked and clean):
            raise RuntimeError(f'{rel} is not committed as it stands')
    return rec


# ---------------------------------------------------------------------------
# building the family with units

def units_kws(coupling: float, tables: str = 'hemibrain') -> dict:
    """The model kwargs that split the family's APL into units (E83's builder; kcq.apl_units)."""
    return {'apl_unit_coupling': float(coupling), AU.TABLES_KW: str(tables)}


def build_units(wiring: str, panel: str, params: Mapping[str, float], coupling: float, tables: str = 'hemibrain',
                orn: Optional[pd.DataFrame] = None):
    """The family on a wiring and a panel's input at `params` with APL split into units (E134's `build_family` with
    `units_kws`): a `Built` as E134's."""
    from experiments import E134_population_baseline as B
    return B.build_family(wiring, panel, dict(params), orn=orn, extra_kws=units_kws(coupling, tables))


def unit_ids(n_units: int) -> List[int]:
    """The units' IDs in olfsysm's order: the hemibrain's (pyolfsysm's distances' index, the order fit_mb_model gives
    the shares) when there are that many, else 0 .. n - 1 (the identity's equal shares)."""
    from pyolfsysm.mb_model import load_apl_unit_distances
    d = load_apl_unit_distances()
    return [int(u) for u in d.index] if len(d) == n_units else list(range(n_units))


def potentials_table(records: Sequence[Mapping], n_units: int) -> pd.DataFrame:
    """The units' potentials of a read's two runs (`kcq.apl_units.RECORDS` after E134's `run_stages`: APL on, then
    off) as one table: rows (condition, window, odor), columns the units."""
    from kcq import stage_readings as R
    if len(records) != len(R.CONDITIONS):
        raise RuntimeError(f'{len(records)} runs of unit potentials recorded; expected {len(R.CONDITIONS)}')
    ids = unit_ids(n_units)
    return pd.concat({c: AU.potentials_frame(r, ids) for c, r in zip(R.CONDITIONS, records)}, names=['condition'])


# ---------------------------------------------------------------------------
# part I: the builder check and the identity

def _mp_fields(mp, prefix: str = 'mp') -> Dict[str, object]:
    """olfsysm's ModelParams as a flat dict of its scalar fields (recursing into its sub-structs)."""
    out = {}
    for k in dir(mp):
        if k.startswith('_'):
            continue
        try:
            v = getattr(mp, k)
        except Exception:
            continue
        if callable(v):
            continue
        if isinstance(v, (bool, int, float, str)):
            out[f'{prefix}.{k}'] = v
        elif type(v).__module__ == 'olfsysm' and prefix.count('.') < 3:
            out.update(_mp_fields(v, f'{prefix}.{k}'))
    return out


def builder_check() -> dict:
    """Part I's builder check: the planner's questions (a) to (e) answered from the code, with file and line evidence
    and the numbers (the units, the largest coupling and its run in olfsysm, the weights, the model parameters beside
    the family's, the re-drawn wiring's unit tables), written to builder_check.json. Builds the family on the hemibrain
    wiring and on CHECK_REDRAWN at their held megamat points, with and without units; runs one simulation each at the
    largest coupling and with the permuted and equal tables."""
    import olfsysm as osm
    from pyolfsysm.mb_model import get_apl_unit_coupling, load_apl_unit_distances
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E83_cross_wiring_fit as E83
    t0 = time.time()
    osd = _olfsysm_dir()
    cpp, mbm, bnd = (osd / 'libolfsysm' / 'src' / 'olfsysm.cpp', osd / 'pyolfsysm' / 'mb_model.py',
                     osd / 'bindings' / 'python' / 'pyolfsysm.cpp')
    shuf = osd / 'pyolfsysm' / 'wpnkc_shuffles.py'
    here = H.HERE / 'experiments'
    rec = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), **_commits())

    # the numbers: the units, the time step, the largest coupling
    d = load_apl_unit_distances()
    mp0 = osm.ModelParams()
    c1 = get_apl_unit_coupling(1.0, dists=d).to_numpy()
    m = max_coupling()
    rows_max = get_apl_unit_coupling(m, dists=d).to_numpy().sum(axis=1).max()
    nums = dict(n_units=int(len(d)), n_edges=int((c1 > 0).sum() // 2), time_dt=float(mp0.time_dt),
                apl_taum=float(mp0.kc.apl_taum), max_total_coupling_at_1=float(c1.sum(axis=1).max()),
                median_total_coupling_at_1=float(np.median(c1.sum(axis=1))), max_coupling=m,
                step_at_max=float(mp0.time_dt / mp0.kc.apl_taum * (1 + rows_max)),
                couplings={c: coupling_value(c) for c in COUPLINGS})

    # the builds: the family and its units on the hemibrain wiring and on a re-drawn one
    builds, keep = {}, {}
    for w in ('real', CHECK_REDRAWN):
        p, _ = F.start_params(w)
        t1 = time.time()
        fam = B.build_family(w, 'megamat', dict(p))
        tf = time.time() - t1
        t1 = time.time()
        uni = build_units(w, 'megamat', p, 1.0)
        tu = time.time() - t1
        mpf, rvf, _ = fam.vars()
        mpu, rvu, _ = uni.vars()
        if mpu.time_dt != mp0.time_dt or mpu.kc.apl_taum != mp0.kc.apl_taum:
            raise RuntimeError("the family's time step or APL time constant is not olfsysm's default")
        ff, fu = _mp_fields(mpf), _mp_fields(mpu)
        mp_diff = {k: [ff.get(k), fu.get(k)] for k in sorted(set(ff) | set(fu)) if ff.get(k) != fu.get(k)}
        cf = dict(zip(fam.sim.__code__.co_freevars, fam.sim.__closure__))
        cu = dict(zip(uni.sim.__code__.co_freevars, uni.sim.__closure__))
        weights_equal = {k: bool(np.array_equal(np.asarray(cf[f'{k}_unscaled'].cell_contents).ravel(),
                                                np.asarray(cu[f'{k}_unscaled'].cell_contents).ravel()))
                         for k in AU.WEIGHTS}
        same = dict(wPNKC=bool(np.array_equal(np.asarray(rvf.kc.wPNKC), np.asarray(rvu.kc.wPNKC))),
                    spont_in=bool(np.array_equal(np.asarray(rvf.kc.spont_in), np.asarray(rvu.kc.spont_in))),
                    wKCKC=float(abs(rvf.kc.wKCKC - rvu.kc.wKCKC).max()),
                    pn_sims=bool(all(np.array_equal(np.asarray(a), np.asarray(b))
                                     for a, b in zip(rvf.pn.pn_sims, rvu.pn.pn_sims))))
        t = AU.tables_of(rvu)
        sums = {}
        for k in ('apl_kc', 'kc_apl', 'apl_pn', 'pn_apl'):
            vals, counts = np.unique(np.round(np.asarray(getattr(t, k).sum(axis=1)).ravel(), 9), return_counts=True)
            sums[k] = {f'{a:g}': int(b) for a, b in zip(vals, counts)}
        builds[w] = dict(family_build_s=round(tf, 1), units_build_s=round(tu, 1), mp_fields_differing=mp_diff,
                         unscaled_weights_equal_family=weights_equal, same_as_family=same,
                         kws=uni.info.get('kws'), tables_sha256=t.digest(), share_row_sums=sums,
                         n_claws=int(t.apl_kc.shape[0]), n_boutons=int(t.apl_pn.shape[0]))
        keep[w] = (t, E83.wiring_parts(w)['W'])
        if w == 'real':
            # one simulation each at the largest coupling and with the permuted and equal tables, in olfsysm
            t1 = time.time()
            r0, _ = fam.sim(dict(p))
            builds[w]['family_sim_s'] = round(time.time() - t1, 1)
            builds[w]['family_rate_on'] = float((r0.to_numpy() > 0).mean())
            t1 = time.time()
            r, _ = uni.sim(dict(p))
            builds[w]['units_sim_s'] = round(time.time() - t1, 1)
            builds[w]['units_rate_on_not_held'] = float((r.to_numpy() > 0).mean())
            for name, c, tb in (('max_coupling_run', m, 'hemibrain'), ('perm1_run', 1.0, 'perm1'),
                                ('equal2_run', 1.0, 'equal2')):
                t1 = time.time()
                ut = build_units(w, 'megamat', p, c, tables=tb)
                r, _ = ut.sim(dict(p))
                tt = AU.tables_of(ut.vars()[1], tb)
                builds[w][name] = dict(ran=True, coupling=c, tables=tb, build_and_sim_s=round(time.time() - t1, 1),
                                       n_units=tt.n_units, tables_sha256=tt.digest(),
                                       rate_on_not_held=float((r.to_numpy() > 0).mean()))
                del ut
                gc.collect()
        del fam, uni
        gc.collect()
    (tr, Wr), (tp, Wp) = keep['real'], keep[CHECK_REDRAWN]
    redrawn = dict(wiring=CHECK_REDRAWN, same_claw_index=bool(Wr.index.equals(Wp.index)),
                   same_bouton_columns=bool(Wr.columns.equals(Wp.columns)),
                   claws_with_another_bouton=int((Wr.to_numpy() != Wp.to_numpy()).any(axis=1).sum()),
                   n_claws=int(Wr.shape[0]),
                   claw_shares_equal=bool(all((getattr(tr, k) != getattr(tp, k)).nnz == 0
                                              for k in ('apl_kc', 'kc_apl'))),
                   bouton_shares_equal=bool(all((getattr(tr, k) != getattr(tp, k)).nnz == 0
                                                for k in ('apl_pn', 'pn_apl'))))

    a_ok = all(all(b['unscaled_weights_equal_family'].values()) and b['same_as_family']['wPNKC']
               and b['same_as_family']['spont_in'] and b['same_as_family']['pn_sims']
               and b['same_as_family']['wKCKC'] == 0.0 for b in builds.values())
    rec.update(numbers=nums, builds=builds, redrawn=redrawn)
    rec['answers'] = {
        'a': dict(
            answer=('yes, with no olfsysm change' if a_ok else 'NO: see builds'),
            how=("olfsysm runs the units with the bouton path and the inhibition among KCs together (sim_KC_layer's "
                 "units branches inhibit claws and boutons by their shares of the units' potentials and drive each unit "
                 "from its shares of the claws' and boutons' input; KC-KC inhibition acts on the KCs, apart). "
                 "pyolfsysm refuses apl_unit_coupling with hardcoded _wAPLKC (the family's breadth-weighted weights), so "
                 "the family is built through pyolfsysm's own units path with _wPNKC = the wiring, and the four "
                 "unscaled APL weights are then set in place in the simulator's closure, which scales them at every "
                 "simulation: breadth weighting kept. No pyolfsysm or olfsysm code is changed; the route steps around "
                 "pyolfsysm's guard rather than through it."),
            evidence=[_where(cpp, r'kc_inh = rv\.kc\.wAPLKC\.cwiseProduct\(rv\.kc\.wAPLKC_units'),
                      _where(cpp, r'claw_apl_input = rv\.kc\.wKCAPL\.transpose\(\)\.cwiseProduct\('),
                      _where(cpp, r'Column bouton_apl_drive_units = rv\.pn\.wPNAPL_units'),
                      _where(cpp, r'KC-KC inhibition \(see p\.kc\.use_kc_kc_inh\)'),
                      _where(cpp, r'check_apl_units\(p, rv\);'),
                      _where(mbm, r"raise NotImplementedError\('apl_unit_coupling not supported w/ hardcoded"),
                      _where(mbm, r'mp\.kc\.n_apl_units = len\(apl_unit_coupling_df\)'),
                      _where(mbm, r'rv\.kc\.apl_unit_coupling = csc_matrix\(apl_unit_coupling_df\.values\)'),
                      _where(mbm, r'wAPLKC_unscaled = rv\.kc\.wAPLKC_unscaled\.copy\(\)'),
                      _where(mbm, r"rv\.kc\.wAPLKC = params\['wAPLKC_scale'\] \* wAPLKC_unscaled"),
                      _where(mbm, r'rv\.kc\.apl_unit_coupling = csc_matrix\(get_apl_unit_coupling\('),
                      _where(H.HERE / 'kcq' / 'apl_units.py', r'^def units_simulator'),
                      _where(here / 'E83_cross_wiring_fit.py', r"if 'apl_unit_coupling' in extra:")],
            numbers=("per build: the unscaled weights equal the family's, wPNKC, spont_in, the PN rates and wKCKC equal "
                     "the family's, and the model parameters that differ (mp_fields_differing); the identity "
                     "(identity.json) runs the equal-share units against the family")),
        'b': dict(
            answer='yes',
            how=("olfsysm's unit tables are read-write in the bindings and checked by olfsysm at every run (shares "
                 "non-negative, each claw's and bouton's summing to 1 or 0); kcq.apl_units.set_tables sets them on a "
                 "built simulator (with their own distances for the coupling), so part P's permuted tables and the "
                 "identity's equal shares run (builds.real.perm1_run, equal2_run)"),
            evidence=[_where(bnd, r'def_readwrite\("wAPLKC_units"'), _where(bnd, r'def_readwrite\("wKCAPL_units"'),
                      _where(bnd, r'def_readwrite\("wAPLPN_units"'), _where(bnd, r'def_readwrite\("wPNAPL_units"'),
                      _where(bnd, r'def_readwrite\("n_apl_units"'), _where(cpp, r'^void check_apl_units'),
                      _where(H.HERE / 'kcq' / 'apl_units.py', r'^def set_simulator_tables')]),
        'c': dict(
            answer=f'{m:.6g}',
            how=("olfsysm throws unless time_dt / apl_taum * (1 + the largest total coupling of a unit) <= 1 (forward "
                 "Euler stays non-negative and stable); a unit's total coupling is linear in the coupling, its largest "
                 f"{nums['max_total_coupling_at_1']:.6g} at coupling 1 ({nums['n_units']} units, {nums['n_edges']} "
                 f"tree edges), time_dt {nums['time_dt']:g} s and apl_taum {nums['apl_taum']:g} s, so the largest "
                 f"coupling is (apl_taum / time_dt - 1) / {nums['max_total_coupling_at_1']:.6g} = {m:.6g} "
                 f"(step {nums['step_at_max']!r}); olfsysm ran a simulation at it (builds.real.max_coupling_run)"),
            evidence=[_where(cpp, r'double const step = p\.time\.dt / p\.kc\.apl_taum \* \(1 \+ max_coupling_sum\)'),
                      _where(mbm, r'^def max_apl_unit_coupling'), _where(mbm, r'^def get_apl_unit_coupling')]),
        'd': dict(
            answer='yes' if redrawn['claw_shares_equal'] and redrawn['same_claw_index'] else 'NO: see redrawn',
            how=("a re-drawn wiring keeps the base wiring's claw rows (index) and bouton columns and moves only which "
                 "column holds each claw's 1; the family's APL weights are per claw from the hemibrain wiring's run "
                 "before the shuffle, and pyolfsysm's unit shares are per claw (KC, claw ID) and per bouton, whatever "
                 f"bouton the claw takes; on {CHECK_REDRAWN} the claws' and boutons' unit shares equal the hemibrain "
                 "wiring's exactly (redrawn)"),
            evidence=[_where(shuf, r'stay with their rows'),
                      _where(here / 'E10_joint_fit.py', r"wnorm = \{k: pd0\[k\] / pd0\[f'\{k\}_scale'\]"),
                      _where(here / 'E10_joint_fit.py', r'wPNKC = shuffle_wPNKC\(wPNKC, method'),
                      _where(mbm, r"name2unit_fracs\['wAPLKC'\] = _apl_unit_fracs\(apl2kc_df, claw_cols"),
                      _where(mbm, r"name2unit_fracs\['wAPLPN'\] = _apl_unit_fracs\(apl2pn_df, bouton_levels")]),
        'e': dict(
            answer='yes, for odor x unit tables of potentials',
            how=("E79 reads odor x APL unit mean potentials (from E2's saved CSVs) into posterior-view maps over the "
                 "calyx's APL nodes and takes the share of the first singular vector; olfsysm does not record the units' "
                 "potentials in the family's simulator, so this experiment integrates them again "
                 "(kcq.apl_units.unit_potentials, checked against olfsysm's mean) and saves their window means as odor x "
                 "unit tables beside each read"),
            evidence=[_where(here / 'E79_apl_calyx_constraints.py', r'^def model_maps'),
                      _where(here / 'E79_apl_calyx_constraints.py', r'^def svd_shared'),
                      _where(here / 'E79_apl_calyx_constraints.py', r'^def load_unit_potentials'),
                      _where(cpp, r'rv\.kc\.apl_unit_inh_sims\.at\(i\) = inh_units'),
                      _where(cpp, r'ensure_rec\(rv\.kc\.inh_sims, p\.kc\.save_inh_sims, 1\)'),
                      _where(H.HERE / 'kcq' / 'apl_units.py', r'^def unit_potentials')]),
    }
    rec['outcome_z'] = not a_ok
    rec['seconds'] = round(time.time() - t0, 1)
    _write_json(out_dir() / 'builder_check.json', rec)
    return rec


def _stage_diffs(a: Mapping[str, pd.DataFrame], b: Mapping[str, pd.DataFrame]) -> Dict[str, float]:
    """Per stage table the two runs share, the largest absolute difference (-1 where shapes differ)."""
    out = {}
    for k in sorted(set(a) & set(b)):
        if k in ('responses', 'spike_counts'):
            continue
        x, y = a[k], b[k]
        if not isinstance(x, pd.DataFrame) or not isinstance(y, pd.DataFrame):
            continue
        out[k] = (-1.0 if x.shape != y.shape
                  else float(np.max(np.abs(x.to_numpy(dtype=float) - y.to_numpy(dtype=float)))))
    return out


def _saved_stage_diffs(fresh: Mapping[str, pd.DataFrame], saved: Mapping[str, pd.DataFrame]) -> Dict[str, float]:
    """`_stage_diffs` of a fresh run against a saved one as loaded (E136's `load_read`), like for like: a saved run's
    '<stage>_pre' holds the settled pre-odor levels and E90's window is its '<stage>_pre_e90' (stage_readings'
    `apply_settled`), so those are compared with the fresh run's '<stage>_pre_settled' and '<stage>_pre'; APL's table on
    the columns both have (E90's saved runs have no settled column)."""
    s = dict(saved)
    for k in [k[:-len('_pre_e90')] for k in saved if k.endswith('_pre_e90')]:
        s[f'{k}_pre_settled'] = saved[f'{k}_pre']
        s[f'{k}_pre'] = saved[f'{k}_pre_e90']
    f = dict(fresh)
    if isinstance(f.get('apl'), pd.DataFrame) and isinstance(s.get('apl'), pd.DataFrame):
        cols = [c for c in f['apl'].columns if c in s['apl'].columns]
        f['apl'], s['apl'] = f['apl'][cols], s['apl'][cols]
    return _stage_diffs(f, s)


def claw_identity(wiring: str = 'real', coupling: float = IDENTITY_COUPLING,
                  odors: Sequence[str] = CLAW_IDENTITY_ODORS) -> dict:
    """The units' reading against olfsysm's own on two odors: the family with the hemibrain's units at `coupling` on
    the megamat input restricted to `odors`, built with olfsysm's dynamics recorded (its per-unit potentials among
    them), APL on at the wiring's held megamat point; the potentials integrated again (`kcq.apl_units.unit_potentials`)
    against olfsysm's apl_unit_inh_sims, and the claws read with each claw's own inhibition against olfsysm's
    claw_sims, at every step after the first."""
    from pyolfsysm.mb_model import get_sim_var
    from experiments import E10_joint_fit as J
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E83_cross_wiring_fit as E83
    t0 = time.time()
    Pp = E83.wiring_parts(wiring)
    orn = B.panel_input('megamat')
    cols = [c for c in orn.columns if H.odor_abbrev(c) in odors]
    p, _ = F.start_params(wiring)
    wnorm, W = Pp['wnorm'], Pp['W']
    wAPLKC = J.breadth_weights(wnorm['wAPLKC'], Pp['breadth'], E83.BREADTH_K)
    kws = dict(J.base_kws(None), **units_kws(coupling), kc_kc_inh=p['wKCKC_scale'], kc_kc_tau=J.TAU,
               return_dynamics=True, delete_pretime=False)
    sim, cells, info = AU.units_simulator(orn[cols], p, kws, W, dict(wAPLKC=wAPLKC, wKCAPL=wnorm['wKCAPL'],
                                                                      wAPLPN=wnorm['wAPLPN'], wPNAPL=wnorm['wPNAPL']))
    mp, rv = cells['mp'].cell_contents, cells['rv'].cell_contents
    sim(dict(p))
    btn = get_sim_var(rv.pn, 'bouton_sims')
    inh = get_sim_var(rv.kc, 'inh_sims')
    claws = get_sim_var(rv.kc, 'claw_sims')
    units = get_sim_var(rv.kc, 'apl_unit_inh_sims')
    step = AU._UnitStep(mp, rv)
    Wm = W.to_numpy(dtype=float)
    wk = np.asarray(rv.kc.wAPLKC, dtype=float).ravel()
    res = dict(wiring=wiring, coupling=coupling, odors=[H.odor_abbrev(c) for c in cols], n_units=step.n,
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
        x = AU.claw_inputs_units(Wm, b[:, ok], u[:, ok - 1], wk, rv.kc.wAPLKC_units)
        c = np.asarray(claws[i])[:, ok]
        res['claw_values_differ'] += int((x != c).sum())
        res['claw_max_abs_diff'] = max(res['claw_max_abs_diff'], float(np.max(np.abs(x - c))))
        res['claw_max_abs'] = max(res['claw_max_abs'], float(np.max(np.abs(c))))
        res['steps_compared'] += int(len(ok))
    res['seconds'] = round(time.time() - t0, 1)
    del sim, cells, rv, btn, claws, units
    gc.collect()
    return res


def part_identity(wirings: Sequence[str] = ('real',)) -> dict:
    """Part I's identity, on each of `wirings`: the family through this path without units (E134's `build_family`, E83's
    builder) at its saved runs' parameters returns its saved megamat (E134's megamat_held) and APL16 (E90's part B, the
    wiring's fit) runs with 0 differing spike counts and responses, APL on and off; the units with every synapse shared
    equally by two units (IDENTITY_TABLES) return the same, with their claws and stages beside; and the units' reading
    against olfsysm's own on two odors (`claw_identity`). identity.json, with the timings; RuntimeError if a count
    differs."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments import E83_cross_wiring_fit as E83
    from kcq import stage_readings as R
    t0 = time.time()
    rec = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=require_lock()['sha256'], wirings={}, **_commits())
    for w in wirings:
        rw = {}
        for panel in ('megamat', 'apl16'):
            saved = F.load_read(F.ReadPoint(F.FAMILY, panel, w, None))
            if saved is None:
                raise FileNotFoundError(f"the family's {panel} run on {w} is not saved")
            if panel == 'apl16':
                p = dict(E83.saved_fit(w)['p'])
                poff = dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0)
            else:
                p = {k: float(v) for k, v in saved.info['params'].items()}
                poff = {k: float(v) for k, v in saved.info['params_off'].items()}
            t1 = time.time()
            fam = B.build_family(w, panel, dict(p))
            tb = time.time() - t1
            t1 = time.time()
            of = B.run_stages(B.Point(panel, 'held', w), fam, p, poff)
            tr = time.time() - t1
            chk = {f'{c}_{k}': B._differ(H.abbrev_columns(of[c][k]), H.abbrev_columns(saved.conditions[c][k]))
                   for c in R.CONDITIONS for k in ('spike_counts', 'responses')}
            rp = dict(saved=saved.tag, source=saved.source, differ=chk, build_s=round(tb, 1),
                      two_runs_with_stages_s=round(tr, 1),
                      stages_vs_saved={c: _saved_stage_diffs(of[c], saved.conditions[c]) for c in R.CONDITIONS})
            del fam
            gc.collect()
            t1 = time.time()
            uni = build_units(w, panel, p, IDENTITY_COUPLING, tables=IDENTITY_TABLES)
            tb = time.time() - t1
            AU.RECORDS.clear()
            t1 = time.time()
            ou = B.run_stages(B.Point(panel, 'held', w), uni, p, poff, claw_reader=AU.UnitsClawReader())
            tr = time.time() - t1
            rp['equal_shares'] = dict(
                tables=IDENTITY_TABLES, coupling=IDENTITY_COUPLING, build_s=round(tb, 1),
                two_runs_with_stages_s=round(tr, 1),
                differ={f'{c}_{k}': B._differ(ou[c][k], of[c][k]) for c in R.CONDITIONS
                        for k in ('spike_counts', 'responses')},
                stages_vs_family={c: _stage_diffs(ou[c], of[c]) for c in R.CONDITIONS},
                potentials_recorded=len(AU.RECORDS))
            AU.RECORDS.clear()
            del uni, of, ou
            gc.collect()
            if panel == 'megamat':
                # the time a read's last step takes with the hemibrain's units (both runs, every stage, the units'
                # potentials integrated again), at the held point, not held again; nothing is saved
                t1 = time.time()
                uh = build_units(w, panel, p, IDENTITY_COUPLING)
                tb = time.time() - t1
                t1 = time.time()
                B.run_stages(B.Point(panel, 'held', w), uh, p, poff, claw_reader=AU.UnitsClawReader())
                rp['hemibrain_units_timing'] = dict(
                    coupling=IDENTITY_COUPLING, n_units=int(uh.vars()[0].kc.n_apl_units), build_s=round(tb, 1),
                    two_runs_with_stages_s=round(time.time() - t1, 1), potentials_recorded=len(AU.RECORDS))
                AU.RECORDS.clear()
                del uh
                gc.collect()
            rw[panel] = rp
        rw['claw_identity'] = claw_identity(w)
        rec['wirings'][w] = rw
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = all(all(v == 0 for v in rw[p]['differ'].values())
                       and all(v == 0 for v in rw[p]['equal_shares']['differ'].values())
                       for rw in rec['wirings'].values() for p in ('megamat', 'apl16'))
    ci = [rw['claw_identity'] for rw in rec['wirings'].values()]
    rec['units_reading_matches_olfsysm'] = all(
        c['potentials_max_abs_diff'] <= 1e-9 * max(c['potentials_max_abs'], 1e-300)
        and c['claw_max_abs_diff'] <= 1e-9 * max(c['claw_max_abs'], 1e-300) for c in ci)
    _write_json(out_dir() / 'identity.json', rec)
    if not rec['exact']:
        raise RuntimeError(f'the identity fails: {json.dumps(rec, default=_json_default)}')
    return rec


# ---------------------------------------------------------------------------
# the reads (parts U and P)

def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read(coupling: str, tables: str, panel: str, wiring: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read: E136's `read_at` of `unit_arm(coupling, tables)` (registered for the call with E136's `extra_arms`) at
    z = 0 on the wiring and panel, both rates held at the panel's operating point, claimed under out_dir()/claims/ (None
    if done or claimed elsewhere; released on failure), saved in read_dirs() (E134's step-3 layout); then the units'
    potentials of its two runs (odor x unit window means, `potentials_table`) saved beside the run
    (<tag>_unit_potentials.parquet) and in out_dir()/unit_potentials/<tag>.parquet. Its row (with the coupling, the
    tables and the lock's sha256) in reads_<host>_<lane>.csv."""
    from experiments import E136_stage_population_fit as F
    tag = read_tag(coupling, tables, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    arm = unit_arm(coupling, tables)
    AU.RECORDS.clear()
    with F.extra_arms(arm):
        row = F.read_at(tag, arm.name, {}, wiring, panel, None, lane, out_dir(), read_dirs(), reclaim=reclaim,
                        done=done, extra=dict(coupling=coupling, coupling_value=arm.kws['apl_unit_coupling'],
                                              tables=tables, lock_sha256=lock['sha256']),
                        label='E162', script=SCRIPT)
    if row is None:
        return None
    n = len(next(iter(next(iter(AU.RECORDS[0]['potentials'].values())).values())))
    pot = potentials_table(AU.RECORDS, n)
    AU.RECORDS.clear()
    for d in read_dirs():
        _put_parquet(pot, Path(d) / f'{tag}_unit_potentials.parquet')
    _put_parquet(pot, out_dir() / 'unit_potentials' / f'{tag}.parquet')
    gc.collect()
    return row


def part_read(lane: str, part: str = 'U', reverse: bool = False, reclaim: bool = False) -> None:
    """A lane of reads of part U or P (`planned_reads`), the list reversed with `reverse`, skipping what is done or
    claimed elsewhere."""
    require_lock()
    jobs = planned_reads(part)
    for c, t, p, w in (jobs[::-1] if reverse else jobs):
        read(c, t, p, w, lane, reclaim, set(reads_table().tag))


# ---------------------------------------------------------------------------
# part S (after the reads)

def apl_map_shared(potentials: pd.DataFrame) -> dict:
    """How much of a model's APL map is one pattern shared by all odors (part S, beside): E79's `svd_shared` on an
    odor x unit table of mean potentials, with each odor's mean kept and removed."""
    from experiments.E79_apl_calyx_constraints import svd_shared
    X = potentials.to_numpy(dtype=float)
    return dict(shared=svd_shared(X, False)[0], shared_demeaned=svd_shared(X, True)[0], n_odors=int(X.shape[0]),
                n_units=int(X.shape[1]))


def part_score() -> dict:
    """Part S: the classes as scored in E139 over the five wirings, "nothing" / "does something" / "the order's", the
    co-response and zones once E160's lock and part Z exist, the bands, the APL-effect statistics, the APL maps. Written
    after part U's reads."""
    raise NotImplementedError("part S is written after part U's reads")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'check', 'identity', 'read', 'score'))
    ap.add_argument('--set', default='U', choices=('U', 'P'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--wirings', nargs='+', default=['real'], help='identity: the wirings to check')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f'E162 lock written ({rec["sha256"][:12]}): commit {LOCK_COPY.relative_to(H.HERE)}', flush=True)
    elif a.part == 'check':
        rec = builder_check()
        print(json.dumps({k: v['answer'] for k, v in rec['answers'].items()}, indent=1), flush=True)
    elif a.part == 'identity':
        rec = part_identity(a.wirings)
        print(f"E162 identity: exact {rec['exact']}, units' reading as olfsysm's {rec['units_reading_matches_olfsysm']}, "
              f"{rec['seconds']:.0f} s", flush=True)
    elif a.part == 'read':
        part_read(a.lane, a.set, a.reverse, a.reclaim)
    else:
        part_score()


if __name__ == '__main__':
    main()

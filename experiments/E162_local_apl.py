#!/usr/bin/env python3
"""E162, a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the
coupling between units, on the hemibrain wiring against re-drawn wirings without spatial order (experiment_priorities.md,
E162; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37; moved on Tom's request of
2026-12-03 about 11:33, relayed by hal at 11:35; claimed by hal 2026-12-03 12:06; code by hal's Opus code subagent,
claude-opus-5-5). No fit, no search, no gate adopted, no setting chosen.

"The family", the classes as scored, the bar and the wirings S and T as in E136 and E139; the readings as in E134. A
read (`run_read`, as E163's) is the family with APL split into units, built from the family's saved run on the panel
and wiring (E161's `start_point`), both rates held again at that run's own two response counts (E161's `family_counts`
and `hold_arm`; E136's `read_targets` recorded beside) as E139's settings were held (the threshold with APL off, then
the APL->KC scale with KC->APL and bouton->APL tied, APL->bouton kept), as viki's planner ruled at 12:55 for E160 to
E163 (notes/E161_rulings.md, point 1; the entry's E71 form is not read) and, for the start and targets, at 16:32
(notes/E162_rulings.md, point 1). Every read stops unless its threshold factor is 1 and its APL-off run is the family's
saved one, count for count (`apl_off_check`; with APL off the units act on nothing), and unless the build passes the
weights' checks (`check_build`). The bar is megamat's spreads as E136 scored them (against its held-out half of the
flies), with the spreads against all flies beside (notes/E161_rulings.md, point 3).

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
- identity: part I's identity through the read's path, per wiring (`part_identity`, `identity_on`;
  identity_<wiring>.json): the units with every synapse shared equally by two units at coupling 1 return the family's
  saved run on all four panels (both hold factors 1, 0 differing counts); the hemibrain's units pass the weights' checks
  on the wiring, with the hemibrain wiring's claw index and unit tables; on the hemibrain wiring the units' claws and
  potentials as read equal olfsysm's own at couplings 0, 1 and the largest. A lane runs a wiring's identity before its
  reads and reads no wiring whose identity is not exact; identity-family is part I's first identity (identity.json,
  the builder's record);
- read: part U (the five couplings on the hemibrain wiring and the four re-drawn ones, 25 reads per panel) and part P
  (the permuted units, 4 reads per panel), lanes and claims as E136's;
- rulings: the score's rulings' record (experiments/E162_rulings.json, the same bytes in results/; commit it before
  the score): the rulings of 16:32, the readings taken from E161's and E163's scores so that the three read alike, and
  the score's open points (OPEN_POINTS) as ruled after the score (`after_the_score`: a coupling that moves on one to
  three wirings gives values and no class, and (c) applies wherever no coupling is the order's or does something);
- score: part S, after the reads (`part_score`: the gate as scored in E139 over the five wirings, the entry's classes
  "nothing", "does something" and "the order's" per coupling, the letter of record, at matched response rates and
  under the all-flies spreads and under every open point's alternatives; beside, every stage and view, the held-out
  somata, the co-response, the permuted units, the check at the largest coupling, the bands, the APL-effect
  statistics, the units' potentials and how much of the model's APL map is one pattern shared by all odors,
  `apl_map_shared`; the zones are not read while E160's part Z is not written);
- variants: the model-output archive's table of the reads (`write_variants`: variants.csv in results/, one row per
  read the archive holds, for its params.csv; no simulation).

Outputs: results/E162_local_apl/ in the shared directory (lock.json, builder_check.json, identity.json,
identity_<wiring>.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/,
unit_potentials/<tag>.parquet; the score's rulings.json, classes.json, score_*.csv, score_open_points.json and
provenance_score.json; the first score's classes.json, score_open_points.json and rulings.json, kept as they stood
before the ruling, in score_before_ruling/); runs in
outputs/E162_local_apl/read/ and the archive's data/model_outputs/E162_local_apl/read/ (E134's step-3 layout, with
<tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E162_local_apl --part lock      # then commit experiments/E162_lock.json
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part identity --wirings real     # part I at the pushed commit
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part read --set U --lane <host>[-<n>] [--reverse]
    ./venv/bin/python -u -m experiments.E162_local_apl --part rulings    # then commit experiments/E162_rulings.json
    nice -n 10 ./venv/bin/python -u -m experiments.E162_local_apl --part score   # from a clean checkout
    ./venv/bin/python -u -m experiments.E162_local_apl --part variants   # then archive_tools/archive_model_outputs.py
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
IDENTITY_COUPLING_NAME = '1'
# the hemibrain's unit tables as pyolfsysm builds them (builder_check.json, every wiring: the claws keep their index)
HEMIBRAIN_TABLES_SHA256 = 'c9a20cfb1279acd30ea3614fb8d4dd0bbebad7b82e4b6d739b6de093e5ed0ebd'
# the couplings at which the units' reading is checked against olfsysm's own on the hemibrain wiring (the ladder's ends)
CLAW_IDENTITY_COUPLINGS: Tuple[str, ...] = ('0', '1', 'max')
# viki's planner's rulings before part U (2026-12-03 16:32): the read's start and targets, the APL-off check, the
# weights' checks, the identity through the read's path
RULINGS = dict(note='notes/E162_rulings.md', edits='notes/E162_rulings_edits.md',
               planner='planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 16:19')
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
    """'U<coupling>' for the hemibrain's units, 'U<coupling>_<tables>' for others (e.g. 'U0.3', 'U1_perm2'; the
    identity's 'U1_equal2')."""
    if coupling not in COUPLINGS or tables not in TABLES + (IDENTITY_TABLES,):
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
        base=("the unrefitted family with its single APL: its saved run on the same panel and wiring (E161's "
              "start_point: megamat E134's megamat_held, validation2 E136's family read, the mixtures E134's "
              "mixtures_held, APL16 E90's part B at the wiring's own fit)"),
        redrawn=("P3, P4, M2, M3: a claw keeps its place, its claw index and its APL synapses (and so its unit shares) "
                 "and takes another bouton (shuffle_wPNKC moves only which column holds each claw's 1)"),
        permuted=dict(seeds=list(PERM_SEEDS), couplings=list(PERM_COUPLINGS), wiring='real',
                      rule=("the claws' unit shares (APL->claw and claw->APL rows together) permuted among claws of one "
                            "KC type, the boutons' (both rows together) among boutons, numpy default_rng(seed); rows "
                            "move only among rows with shares on the same sides, so every claw's and bouton's summed "
                            "weight is kept (kcq.apl_units.permuted)")),
        panels=list(F.READ_PANELS),
        reads=dict(U=len(planned_reads('U')), P=len(planned_reads('P')),
                   definition=("one coupling (and tables) on one wiring and one panel (`run_read`, as E163's "
                               "run_read): built by `build_units` from the base's saved run on the panel and wiring "
                               "(E161's start_point), held by `hold` to that run's own two counts, the APL-off check "
                               "and the build's checks, both conditions run with every stage, the claws read by "
                               "kcq.apl_units.UnitsClawReader; 'a read' of the entry is the four panels; E136's "
                               "read_at is not the read")),
        start=dict(
            definition=("each read starts from the base's saved run on its panel and wiring (E161's start_point, its "
                        "APL-on parameters) and holds both rates at that run's own two response counts (E161's "
                        "family_counts); E136's read_targets are recorded beside (read_target_off, read_target_on)"),
            ruling="viki's planner, 2026-12-03 16:32 (notes/E162_rulings.md, point 1; E161's point 2, E163's point 3)"),
        apl_off_check=("in every read: RuntimeError (claim released) unless the hold's threshold factor is exactly 1 and "
                       "its APL-off spike counts and responses differ in 0 entries from the base's saved APL-off run "
                       "(with APL off the units act on nothing); both in the read's row (`apl_off_check`; "
                       "notes/E162_rulings_edits.md, edit 2)"),
        weights_checks=dict(
            support=("a build is refused when a claw or bouton has a non-zero given weight and unit shares that sum to "
                     "0 (kcq.apl_units.support / check_support)"),
            built_vs_given=("the given KC->APL, APL->bouton and bouton->APL weights equal pyolfsysm's own to "
                            f"{AU.BUILT_EQUAL_TOL:g} (relative; kcq.apl_units.check_built_vs_given); a larger "
                            "difference stops the read and returns to a planner; recorded in each read's info and in "
                            "part I's record"),
            tables_sha256=("the hemibrain's unit tables on every wiring are those of the hemibrain wiring, sha256 "
                           f"{HEMIBRAIN_TABLES_SHA256}"),
            edit="notes/E162_rulings_edits.md, edit 3"),
        route=("pyolfsysm refuses apl_unit_coupling with given APL weights (fit_mb_model's NotImplementedError), "
               "having no unit shares for them; the units are built through pyolfsysm's own units path on the same "
               "wiring, which gives the shares, and the four unscaled weights are then set in the simulator "
               "(kcq.apl_units.units_simulator), as E77, E83 and E161 set weights; no olfsysm or pyolfsysm code or "
               "default changes (notes/E162_rulings.md, point 2: acceptable as queue code)"),
        identity=dict(
            definition=("part I through the read's path, at the committed lock, per wiring (identity_<wiring>.json): "
                        "the equal-shares units ('equal2') at coupling 1 through `run_read` return the base's saved run "
                        "on all four panels (both hold factors 1, 0 differing spike counts and responses, APL on and "
                        "off); the hemibrain's units built on the wiring pass the weights' checks, with the builder "
                        "check's (d) on a re-drawn wiring (the hemibrain wiring's claw index and tables' sha256); on "
                        "the hemibrain wiring the units' reading equals olfsysm's own at couplings 0, 1 and the "
                        "largest (claw_identity, to 1e-9)"),
            lanes=("a lane reads no wiring whose identity is not written and exact under this lock; it runs a missing "
                   "one itself first (claimed), and a wiring whose identity is not exact is not read"),
            edit="notes/E162_rulings_edits.md, edits 4 and 6"),
        hold=dict(
            form='E139',
            definition=("E161's hold_arm (pyolfsysm.tuning's hold_rates on the read's own model, E161's HOLD_FORMS"
                        "['E139']): from `start`, the somatic threshold bisected with APL off, then one factor on the "
                        "APL->KC scale with KC->APL and bouton->APL tied (brackets 0.1 to 10 from the read's start), "
                        "to `start`'s two counts; APL->bouton and KC-KC stay the family's"),
            fails=("E139's rule: a read whose hold ends at a bracket's bound or whose response rate is more than E136's "
                   f"HOLD_TOL ({F.HOLD_TOL}, relative) from its target; such a read gets no class"),
            ruling=("viki's planner, 2026-12-03 12:55 (notes/E161_rulings.md, point 1): E160 to E163 hold as E139's "
                    "settings were held; the entry's E71 form is not read; the start and targets as ruled at 16:32 "
                    "(notes/E162_rulings.md, point 1)")),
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
        rulings=[dict(note='notes/E161_rulings.md', time='2026-12-03 12:55',
                      planner='planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 12:40'),
                 dict(RULINGS, time='2026-12-03 16:32')],
        supersedes=dict(lock_sha256='f41d5adf40cab2704a6a69fd580fb9616541976d7ef24b123578ec1e5536e604',
                        why="the start and targets, the APL-off check, the weights' checks and the route as ruled at "
                            "16:32, before any arm was read"),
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


def part_identity_family(wirings: Sequence[str] = ('real',)) -> dict:
    """Part I's first identity (the builder's record, kept as it stood: identity.json), on each of `wirings`: the family through this path without units (E134's `build_family`, E83's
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
# a read (parts U and P; part I's identity goes through the same path)

def check_build(built, tables: str) -> dict:
    """The units' build record of a read's model (its info's 'apl_unit_build', kcq.apl_units' `units_simulator`)
    checked as the rulings' edit 3 asks: no claw or bouton with a given weight and no shares (refused at the build,
    checked again here), the given KC->APL, APL->bouton and bouton->APL weights equal to pyolfsysm's own to 1e-9
    (relative), the tables those asked for, and the hemibrain's tables those of the hemibrain wiring on every wiring
    (HEMIBRAIN_TABLES_SHA256). Returns the record; RuntimeError (ValueError for the support) otherwise."""
    rec = built.info.get('apl_unit_build')
    if not rec:
        raise RuntimeError('the model was not built with APL units')
    AU.check_support(rec['support'])
    AU.check_built_vs_given(rec['built_vs_given'])
    if rec['tables'] != tables:
        raise RuntimeError(f"built with the tables {rec['tables']!r}, asked for {tables!r}")
    if tables == 'hemibrain' and rec['tables_sha256'] != HEMIBRAIN_TABLES_SHA256:
        raise RuntimeError(f"the hemibrain's unit tables have sha256 {rec['tables_sha256']}, not the hemibrain "
                           f"wiring's {HEMIBRAIN_TABLES_SHA256}")
    return rec


def apl_off_check(hold: Mapping, start) -> dict:
    """The rulings' edit 2, in every read: the hold's threshold factor must be exactly 1 and its APL-off spike counts
    and responses must differ in 0 entries from the base's saved APL-off run (`start`; with APL off the units act on
    nothing, so the APL-off run is the family's own). Returns dict(thr_factor, apl_off_spike_counts_differ,
    apl_off_responses_differ); RuntimeError otherwise (the builder's failure, not a result)."""
    from experiments import E161_kc_specific_gains as E161
    resp, counts = hold['off']
    rec = dict(thr_factor=float(hold['thr_factor']),
               apl_off_spike_counts_differ=E161._differ(counts, start.conditions['off']['spike_counts']),
               apl_off_responses_differ=E161._differ(resp, start.conditions['off']['responses']))
    if rec['thr_factor'] != 1.0 or rec['apl_off_spike_counts_differ'] != 0 or rec['apl_off_responses_differ'] != 0:
        raise RuntimeError(f"the APL-off check fails (the builder's failure, not a result): {rec}")
    return rec


def _peak_rss_gb() -> float:
    """The process's peak resident memory so far (GB; Linux ru_maxrss in KB)."""
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def run_read(coupling: str, tables: str, panel: str, wiring: str, label: str = 'E162') -> dict:
    """One read without claiming or saving, as E163's `run_read` (the rulings' point 1 and edit 1): the family with APL
    as units (`build_units`) built from the base's saved run on the panel and wiring (E161's `start_point`), both rates
    held at that run's own response counts (E161's `family_counts` and `hold_arm`: E139's hold), E136's `read_targets`
    beside; the build's checks (`check_build`) and the APL-off check (`apl_off_check`); both conditions run with every
    stage saved and the claws read with each claw's own inhibition (E134's `run_stages` with kcq.apl_units'
    `UnitsClawReader`), which must give the hold's outputs exactly; the units' potentials of the two runs
    (`potentials_table`).

    Returns:
        dict(coupling, tables, panel, wiring, tag, out (run_stages'), hold, params, params_off, targets (target_off,
        target_on, fraction_off, fraction_on), read_targets (E136's), start (the base's saved run), start_params, built,
        build (`check_build`'s record), apl_off (`apl_off_check`'s), potentials, seconds, peak_rss_gb).
    """
    from experiments import E134_population_baseline as B
    from experiments import E161_kc_specific_gains as E161
    from kcq import stage_readings as R
    t0 = time.time()
    tag = f'{arm_name(coupling, tables)}_{panel}_{wiring}'
    with E161._family_module() as F:
        lock = R.require_lock()
        p0, start = E161.start_point(wiring, panel)
        orn = B.panel_input(panel)
        read_targets = tuple(F.read_targets(wiring, panel, orn.shape[1], lock))
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = build_units(wiring, panel, p0, coupling_value(coupling), tables)
    build = check_build(built, tables)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=f'{label} {tag}')
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{tag}: {hold['on'][0].size} entries, the base's saved run {size}")
    off = apl_off_check(hold, start)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff, claw_reader=AU.UnitsClawReader())
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{tag} {c}: the saved run differs from the hold's outputs")
    pot = potentials_table(list(AU.RECORDS), int(build['n_units']))
    AU.RECORDS.clear()
    return dict(coupling=coupling, tables=tables, panel=panel, wiring=wiring, tag=tag, out=out, hold=hold, params=p,
                params_off=poff, targets=targets, read_targets=read_targets, start=start, start_params=p0, built=built,
                build=build, apl_off=off, potentials=pot, seconds=round(time.time() - t0, 1),
                peak_rss_gb=_peak_rss_gb())


def _plain(x):
    """numpy scalars and tuples as JSON's own types."""
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, np.generic):
        return x.item()
    return x


def save_read(tag: str, rr: Mapping, lane: str, lock: Mapping, part: str = 'read') -> dict:
    """A read's runs saved in `read_dirs` (E134's step-3 layout, with the build's record, the APL-off check and E136's
    read_targets in its info), the units' potentials beside (<tag>_unit_potentials.parquet) and in
    out_dir()/unit_potentials/<tag>.parquet, its row in reads_<host>_<lane>.csv and its provenance
    (H.model_provenance) in provenance_read_<host>_<lane>.json. Returns the row."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    c, t, panel, wiring = rr['coupling'], rr['tables'], rr['panel'], rr['wiring']
    if tag != rr['tag']:
        raise ValueError(f"{tag} is not the read {rr['tag']}")
    built, hold, p, poff = rr['built'], rr['hold'], rr['params'], rr['params_off']
    arm = arm_name(c, t)
    info = _plain(dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, coupling=c,
                       coupling_value=coupling_value(c), tables=t, params=p, params_off=poff,
                       start_params=rr['start_params'], start_run=rr['start'].tag, start_source=rr['start'].source,
                       targets=rr['targets'], read_targets=rr['read_targets'], apl_unit_build=rr['build'],
                       apl_off=rr['apl_off'],
                       hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                       lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, part=part, time=_now()))
    R.save_step3_run(tag, rr['out'], built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    _put_parquet(rr['potentials'], out_dir() / 'unit_potentials' / f'{tag}.parquet')
    t_off, t_on, f_off, f_on = rr['targets']
    rt = rr['read_targets']
    row = dict(tag=tag, arm=arm, coupling=c, coupling_value=coupling_value(c), tables=t,
               tables_sha256=rr['build']['tables_sha256'], n_units=int(rr['build']['n_units']), panel=panel,
               wiring=wiring, half=None, start_run=rr['start'].tag, **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()})
    for cc in R.CONDITIONS:
        resp = rr['out'][cc]['responses']
        row.update({f'rate_{cc}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{cc}': float(rr['out'][cc]['spike_counts'].to_numpy(dtype=float).max())})
    row.update(target_on=int(t_on), target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off),
               read_target_off=int(rt[0]), read_target_on=int(rt[1]),
               thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']),
               at_bound_thr=bool(hold['at_bound_thr']), at_bound_apl=bool(hold['at_bound_apl']),
               hold_n_sims=int(hold['n_sims']),
               apl_off_spike_counts_differ=rr['apl_off']['apl_off_spike_counts_differ'],
               apl_off_responses_differ=rr['apl_off']['apl_off_responses_differ'],
               **{f'built_vs_given_{k}': float(v) for k, v in rr['build']['built_vs_given'].items()},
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


# ---------------------------------------------------------------------------
# part I's identity through the read's path (the rulings' edit 6), per wiring

def identity_path(wiring: str) -> Path:
    """results/E162_local_apl/identity_<wiring>.json."""
    return out_dir() / f'identity_{wiring}.json'


def identity_state(wiring: str, lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' (written under the committed lock and not exact: the wiring's reads stop) or 'missing' (not
    written, or under another lock)."""
    rec = _read_json(identity_path(wiring))
    lock = lock if lock is not None else require_lock()
    if not rec or rec.get('lock_sha256') != lock['sha256']:
        return 'missing'
    return 'exact' if rec.get('exact') is True else 'failed'


def identity_waits(wiring: str, lock: Optional[Mapping] = None) -> Optional[str]:
    """Why a wiring's reads must wait (None if they need not): its identity is not written under the committed lock, or
    is not exact."""
    st = identity_state(wiring, lock)
    if st == 'exact':
        return None
    if st == 'missing':
        return f'part I is not done on {wiring} under the committed lock (no identity_{wiring}.json)'
    return f'the identity on {wiring} is not exact: its reads stop'


def _reading_matches(ci: Mapping) -> bool:
    """A `claw_identity` record within 1e-9 (relative to the largest values) on the potentials and the claws."""
    return (ci['potentials_max_abs_diff'] <= 1e-9 * max(ci['potentials_max_abs'], 1e-300)
            and ci['claw_max_abs_diff'] <= 1e-9 * max(ci['claw_max_abs'], 1e-300))


def identity_on(wiring: str, lock: Mapping) -> dict:
    """Part I's identity on one wiring through the read's path (the rulings' edit 6), written to
    identity_<wiring>.json:
    - on each of the four panels, the equal-shares units (IDENTITY_TABLES) at coupling 1 through `run_read` (start,
      hold, run) return the base's saved run: both hold factors 1 and 0 differing spike counts and responses, APL on
      and off (every stage beside, like for like);
    - the hemibrain's units at coupling 1 built on the wiring (megamat input) pass the build's checks (`check_build`:
      the weights' support, built_vs_given, the tables' sha256 the hemibrain wiring's), with the builder check's (d):
      the claws' index and bouton columns the hemibrain wiring's;
    - on the hemibrain wiring, the units' reading against olfsysm's own at CLAW_IDENTITY_COUPLINGS (`claw_identity`).
    A check that raises is recorded (exact False) rather than raised. Returns the record."""
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    from experiments import E83_cross_wiring_fit as E83
    from kcq import stage_readings as R
    t0 = time.time()
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=lock['sha256'], rulings=RULINGS, tables=IDENTITY_TABLES, coupling=IDENTITY_COUPLING,
               panels={}, errors={}, **_commits())
    for panel in F.READ_PANELS:
        try:
            rr = run_read(IDENTITY_COUPLING_NAME, IDENTITY_TABLES, panel, wiring, label='E162 identity')
        except (RuntimeError, ValueError) as e:
            rec['errors'][panel] = str(e)
            continue
        start, hold = rr['start'], rr['hold']
        rp = dict(start_run=start.tag, start_source=start.source, targets=_plain(rr['targets']),
                  read_targets=_plain(rr['read_targets']), thr_factor=float(hold['thr_factor']),
                  apl_factor=float(hold['apl_factor']), hold_n_sims=int(hold['n_sims']),
                  differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                          for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                  stages_vs_saved={c: _saved_stage_diffs(rr['out'][c], start.conditions[c]) for c in R.CONDITIONS},
                  apl_unit_build=_plain(rr['build']), apl_off=rr['apl_off'],
                  potentials_shape=list(rr['potentials'].shape), seconds=rr['seconds'],
                  peak_rss_gb=rr['peak_rss_gb'])
        rp['exact'] = bool(rp['thr_factor'] == 1.0 and rp['apl_factor'] == 1.0
                           and all(v == 0 for v in rp['differ'].values()))
        rec['panels'][panel] = rp
        print(f"E162 identity {wiring} {panel}: exact {rp['exact']}, hold x{rp['thr_factor']:.6g} / "
              f"x{rp['apl_factor']:.6g} in {rp['hold_n_sims']} simulations, {rp['seconds']:.0f} s", flush=True)
        del rr
        gc.collect()
    W, W0 = E83.wiring_parts(wiring)['W'], E83.wiring_parts('real')['W']
    hb = dict(claw_index_as_hemibrain_wiring=bool(W.index.equals(W0.index)),
              bouton_columns_as_hemibrain_wiring=bool(W.columns.equals(W0.columns)))
    try:
        p0, _ = E161.start_point(wiring, 'megamat')
        t1 = time.time()
        uh = build_units(wiring, 'megamat', p0, IDENTITY_COUPLING)
        hb['build_s'] = round(time.time() - t1, 1)
        hb['build'] = _plain(check_build(uh, 'hemibrain'))
        hb['tables_sha256_as_hemibrain'] = hb['build']['tables_sha256'] == HEMIBRAIN_TABLES_SHA256
        del uh
        gc.collect()
    except (RuntimeError, ValueError) as e:
        rec['errors']['hemibrain_units'] = str(e)
    rec['hemibrain_units'] = hb
    if wiring == 'real':
        rec['claw_identity'] = {c: claw_identity(wiring, coupling_value(c)) for c in CLAW_IDENTITY_COUPLINGS}
    rec['units_reading_matches_olfsysm'] = all(_reading_matches(ci) for ci in rec.get('claw_identity', {}).values())
    rec['exact'] = bool(not rec['errors'] and len(rec['panels']) == len(F.READ_PANELS)
                        and all(rp['exact'] for rp in rec['panels'].values())
                        and hb['claw_index_as_hemibrain_wiring'] and hb['bouton_columns_as_hemibrain_wiring']
                        and hb.get('tables_sha256_as_hemibrain') is True and rec['units_reading_matches_olfsysm'])
    rec['seconds'] = round(time.time() - t0, 1)
    _write_json(identity_path(wiring), rec)
    return rec


def part_identity(wirings: Sequence[str] = ('real',)) -> Dict[str, dict]:
    """Part I's identity through the read's path (`identity_on`) on each of `wirings`, at the committed lock;
    RuntimeError naming the wirings whose identity is not exact (each record written first)."""
    lock = require_lock()
    recs = {w: identity_on(w, lock) for w in wirings}
    bad = [w for w, r in recs.items() if not r['exact']]
    if bad:
        raise RuntimeError(f'the identity is not exact on {bad}: '
                           + json.dumps({w: recs[w]['errors'] for w in bad}, default=_json_default))
    return recs


def ensure_identity(wiring: str, lane: str, lock: Mapping, reclaim: bool = False) -> bool:
    """Runs part I's identity on a wiring for the lane that reaches it first (claimed as 'identity_<wiring>_<the lock's
    sha256[:12]>' under out_dir()/claims/); False if another process holds that claim (the lane reads other wirings
    meanwhile). The claim is kept once the record is written, exact or not, and released if the run fails before."""
    from experiments import E134_population_baseline as B
    tag = f"identity_{wiring}_{lock['sha256'][:12]}"
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        return False
    try:
        rec = identity_on(wiring, lock)
    except BaseException:
        B.release(tag, root=out_dir())
        raise
    if not rec['exact']:
        print(f"E162 the identity on {wiring} is not exact: its reads stop ({rec['errors']})", flush=True)
    return True


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read(coupling: str, tables: str, panel: str, wiring: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read of one coupling (and tables) on one wiring and panel, claimed by mkdir of out_dir()/claims/<tag>/
    (E134's `claim`; None if done or claimed elsewhere; released on failure): `run_read`, then `save_read`.
    RuntimeError before any claim while the wiring's identity is not exact under the committed lock
    (`identity_waits`)."""
    from experiments import E134_population_baseline as B
    tag = read_tag(coupling, tables, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    why = identity_waits(wiring, lock)
    if why:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E162 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(coupling, tables, panel, wiring)
        row = save_read(tag, rr, lane, lock)
        print(f"E162 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def lane_plan(jobs: Sequence[Tuple[str, str, str, str]], done: set, state: Mapping[str, str]
              ) -> Tuple[List[Tuple[str, str, str, str]], List[str], List[str]]:
    """A lane's next steps from its jobs (coupling, tables, panel, wiring) in order, the tags done and each wiring's
    identity state (`identity_state`): (the jobs to read now, whose wiring's identity is exact; the wirings whose
    identity is missing, in the order their first job comes; the wirings whose identity failed, whose reads stop)."""
    now, missing, failed = [], [], []
    for c, t, p, w in jobs:
        if read_tag(c, t, p, w) in done:
            continue
        st = state[w]
        if st == 'exact':
            now.append((c, t, p, w))
        elif st == 'missing':
            if w not in missing:
                missing.append(w)
        elif w not in failed:
            failed.append(w)
    return now, missing, failed


def part_read(lane: str, part: str = 'U', reverse: bool = False, reclaim: bool = False,
              wait_s: float = 300.0) -> None:
    """A lane of reads of part U or P (`planned_reads`, reversed with `reverse`), skipping what is done or claimed
    elsewhere. A lane reads no wiring whose identity is not written and exact under the committed lock (the rulings'
    edit 6): it runs a missing identity itself before that wiring's reads (`ensure_identity`), does not read a wiring
    whose identity is not exact, and while another process runs a wiring's identity it reads the other wirings, then
    waits `wait_s` and passes again."""
    lock = require_lock()
    jobs = planned_reads(part)
    jobs = jobs[::-1] if reverse else jobs
    wirings = list(dict.fromkeys(w for *_, w in jobs))
    told = set()
    while True:
        waiting = False
        for job in jobs:
            done = set(reads_table().tag)
            state = {w: identity_state(w, lock) for w in wirings}
            now, missing, failed = lane_plan([job], done, state)
            for w in failed:
                if w not in told:
                    print(f'E162 lane {lane}: {identity_waits(w, lock)}', flush=True)
                    told.add(w)
            if missing:
                if not ensure_identity(missing[0], lane, lock, reclaim):
                    waiting = True
                    continue
                state[missing[0]] = identity_state(missing[0], lock)
                now, _, _ = lane_plan([job], done, state)
            for c, t, p, w in now:
                read(c, t, p, w, lane, reclaim, done)
        if not waiting:
            return
        print(f'E162 lane {lane}: waiting {wait_s:.0f} s for an identity another process runs', flush=True)
        time.sleep(wait_s)


# ---------------------------------------------------------------------------
# part S (after the reads)

def apl_map_shared(potentials: pd.DataFrame) -> dict:
    """How much of a model's APL map is one pattern shared by all odors (part S, beside): E79's `svd_shared` on an
    odor x unit table of mean potentials, with each odor's mean kept and removed."""
    from experiments.E79_apl_calyx_constraints import svd_shared
    X = potentials.to_numpy(dtype=float)
    return dict(shared=svd_shared(X, False)[0], shared_demeaned=svd_shared(X, True)[0], n_odors=int(X.shape[0]),
                n_units=int(X.shape[1]))


def potential_spread(X: pd.DataFrame) -> dict:
    """The spread of the units' potentials (the entry's realism, for every coupling) of an odor x unit table: the SD
    across units (mean over odors) and across odors (mean over units), each also over the table's mean, and the range."""
    x = X.to_numpy(dtype=float)
    m = float(x.mean())
    sd_u, sd_o = float(x.std(axis=1, ddof=0).mean()), float(x.std(axis=0, ddof=0).mean())
    return dict(mean=m, sd_across_units=sd_u, sd_across_odors=sd_o, cv_across_units=sd_u / m if m else np.nan,
                cv_across_odors=sd_o / m if m else np.nan, min=float(x.min()), max=float(x.max()))


def map_row(potentials: pd.DataFrame) -> dict:
    """A read's APL map with APL on (`potentials_table`'s rows ('on', 'win', odor), E79's form): `apl_map_shared` and
    `potential_spread` of the window means (of record), and beside of the evoked part (the window mean minus the
    settled pre-odor level, rows ('on', 'pre_settled', odor))."""
    c, w = (potentials.index.get_level_values(i) for i in (0, 1))

    def rows(window):
        return potentials[(c == 'on') & (w == window)].droplevel([0, 1])
    win = rows('win')
    ev = win - rows('pre_settled').reindex(index=win.index, columns=win.columns)
    row = {**apl_map_shared(win), **potential_spread(win)}
    row.update({f'evoked_{k}': v for k, v in {**apl_map_shared(ev), **potential_spread(ev)}.items()
                if k not in ('n_odors', 'n_units')})
    return row


# the co-response's reading of record for the classes and the letter (E161's and E163's (c) and (d): megamat's somata,
# where E160's class of record lies); E161's CO_READINGS beside
CO_RECORD = 'megamat/kc_soma'
# "does something": on this many of U_WIRINGS' five
MOVES_ON = 4
HEMIBRAIN = 'real'
REDRAWN: Tuple[str, ...] = tuple(w for w in U_WIRINGS if w != HEMIBRAIN)
# the entry's outcomes in order (the first that applies)
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'd', 'b', 'c')
# the quantities "the order's" is read on: the megamat stage error (with the bar) and the co-response's |error| at
# CO_RECORD (with the family's spread there)
ORDER_QUANTITIES: Tuple[str, ...] = ('stage', 'coresponse')


def u_arms() -> List[str]:
    """Part U's arms, one per coupling: 'U0' .. 'Umax'."""
    return [arm_name(c) for c in COUPLINGS]


def p_arms() -> List[str]:
    """Part P's arms: the permuted tables at PERM_COUPLINGS ('U0_perm1', 'U1_perm1', 'U0_perm2', 'U1_perm2')."""
    return [arm_name(c, f'perm{s}') for s in PERM_SEEDS for c in PERM_COUPLINGS]


def parse_arm(name: str) -> Tuple[str, str]:
    """(coupling, tables) of an arm's name (`arm_name`'s inverse); ValueError for any other name."""
    m = re.fullmatch(r'U(0\.3|0|1|3|max)(?:_([a-z0-9]+))?', str(name))
    if not m:
        raise ValueError(f'{name!r} is not an arm of E162')
    c, t = m.group(1), m.group(2) or 'hemibrain'
    if arm_name(c, t) != name:
        raise ValueError(f'{name!r} is not an arm of E162')
    return c, t


def lock_reads() -> pd.DataFrame:
    """`reads_table`'s rows read under the committed lock (its sha256): the only rows the score reads."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == require_lock()['sha256']].reset_index(drop=True)


def load_variant_run(pt, claw_after: bool = False):
    """The saved run of an arm's read for E136's score functions (E136's `ReadPoint` with the arm's name as its arm;
    `claw_after` is not used: no arm has a claw threshold), None if absent or read under another lock than the
    committed one."""
    from kcq import stage_readings as R
    c, t = parse_arm(pt.arm)
    try:
        run = R.load_step3_run(read_tag(c, t, pt.panel, pt.wiring), dirs=read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def register(F, names: Sequence[str]) -> None:
    """Registers each arm with E136's score functions (`register_variant`, loader `load_variant_run`)."""
    for v in names:
        parse_arm(v)
        F.register_variant(v, load_variant_run)


def arm_wirings(name: str, reads: pd.DataFrame) -> Tuple[str, ...]:
    """The wirings an arm is read on with all four panels: U_WIRINGS for the hemibrain's tables, the hemibrain wiring
    for the permuted ones; () while a read is missing."""
    from experiments import E136_stage_population_fit as F
    c, t = parse_arm(name)
    ws = U_WIRINGS if t == 'hemibrain' else (HEMIBRAIN,)
    have = set(reads.tag) if len(reads) else set()
    return tuple(ws) if all(read_tag(c, t, p, w) in have for p in F.READ_PANELS for w in ws) else ()


def coresponse_changes(co: pd.DataFrame, name: str, family: str, value: str = 'error',
                       flies: str = 'flies_max_error', wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """Per reading of the co-response table (`co`: E163's `coresponse_table`), an arm's change of |`value`| from the
    family's on each of its wirings ('error' of record, 'matched_error' at matched response rates; read on the error's
    absolute value, E161's point 10), the family's spread (the SD of its |`value`| over its wirings, all eight), the
    two means over the arm's wirings, and 'at_the_flies' (the arm's mean |`value`| inside the most atypical fly's).
    Beside, classing nothing (ruled after the score, edit 7): the signed `value`'s changes ('signed_changes', with
    'arm_signed' and 'family_signed') and the family's signed spread ('signed_spread', the SD of its `value` over its
    wirings)."""
    out = {}
    if not len(co) or value not in co.columns:
        return out
    for reading in dict.fromkeys(co.reading):
        f = co[(co.name == family) & (co.reading == reading)].set_index('wiring')
        a = co[(co.name == name) & (co.reading == reading)].set_index('wiring')
        if wirings is not None:
            a = a[a.index.isin(list(wirings))]
        if not len(f) or not len(a):
            continue
        fa, aa = f[value].abs(), a[value].abs()
        ch = {str(w): float(aa[w] - fa[w]) for w in aa.index if w in fa.index}
        rec = dict(changes=ch, arm_abs={str(w): float(x) for w, x in aa.items()},
                   family_abs={str(w): float(fa[w]) for w in aa.index if w in fa.index},
                   spread=float(fa.std(ddof=1)) if len(fa) > 1 else np.nan, n_family_wirings=len(fa),
                   arm_mean_abs=float(aa.mean()), family_mean_abs_same_wirings=float(fa.reindex(aa.index).mean()),
                   family_mean_abs_all=float(fa.mean()),
                   signed_changes={str(w): float(a[value][w] - f[value][w]) for w in a.index if w in f.index},
                   arm_signed={str(w): float(x) for w, x in a[value].items()},
                   family_signed={str(w): float(f[value][w]) for w in a.index if w in f.index},
                   signed_spread=float(f[value].std(ddof=1)) if len(f) > 1 else np.nan)
        if flies in a.columns:
            rec['at_the_flies'] = bool(rec['arm_mean_abs'] <= float(a[flies].abs().max()))
        out[str(reading)] = rec
    return out


def coupling_class(stage_ch: Mapping[str, float], co_ch: Mapping[str, float], bar: float, co_spread: float,
                   failed: Sequence[str] = (), wirings: Sequence[str] = U_WIRINGS, moves_on: int = MOVES_ON) -> dict:
    """The entry's classes of one coupling from its changes against the base on each wiring of `wirings`: the megamat
    stage error's (`stage_ch`, beyond `bar`) and the co-response's |error| (`co_ch`, beyond the family's spread
    `co_spread`). A wiring with a failed hold (`failed`) has no class there and counts as not moved. 'nothing': no
    wiring moves either; 'does something' (of record): either quantity moves on `moves_on` or more of the wirings,
    each quantity counted by itself, in either direction; 'between' otherwise: moves on one to three wirings: values
    and no class (ruled after the score, point 2); 'not read' while a change is missing. 'cells_beyond': one record per
    moved cell (wiring, quantity 'stage' or 'coresponse', change, bar). Beside (open point 2): 'cls_union' (a wiring
    counts where either moves) and 'cls_same_direction' (a quantity's wirings counted in one direction only)."""
    ws = list(wirings)
    miss = [w for w in ws if not (np.isfinite(stage_ch.get(w, np.nan)) and np.isfinite(co_ch.get(w, np.nan)))]
    if miss or not (np.isfinite(bar) and np.isfinite(co_spread)):
        return dict(cls='not read', cls_union='not read', cls_same_direction='not read', missing=miss)
    bad = set(failed)
    st = {w: bool(abs(stage_ch[w]) > bar and w not in bad) for w in ws}
    co = {w: bool(abs(co_ch[w]) > co_spread and w not in bad) for w in ws}

    def one_direction(moved, ch):
        return max(sum(moved[w] and ch[w] > 0 for w in ws), sum(moved[w] and ch[w] < 0 for w in ws))
    n_st, n_co, n_union = sum(st.values()), sum(co.values()), sum(st[w] or co[w] for w in ws)
    rec = dict(wirings=ws, failed=sorted(bad & set(ws)), bar=float(bar), co_spread=float(co_spread),
               stage_changes={w: float(stage_ch[w]) for w in ws}, co_changes={w: float(co_ch[w]) for w in ws},
               stage_moved=st, co_moved=co, n_stage_moved=int(n_st), n_co_moved=int(n_co), n_union_moved=int(n_union),
               n_stage_one_direction=int(one_direction(st, stage_ch)), n_co_one_direction=int(one_direction(co, co_ch)))
    rec['cells_beyond'] = [dict(wiring=w, quantity=q, change=float(chs[w]), bar=float(b))
                           for w in ws for q, moved, chs, b in (('stage', st, stage_ch, bar),
                                                                ('coresponse', co, co_ch, co_spread)) if moved[w]]

    def cls_of(does: bool) -> str:
        return 'does something' if does else 'nothing' if n_union == 0 else 'between'
    rec['cls'] = cls_of(n_st >= moves_on or n_co >= moves_on)
    rec['cls_union'] = cls_of(n_union >= moves_on)
    rec['cls_same_direction'] = cls_of(rec['n_stage_one_direction'] >= moves_on or rec['n_co_one_direction'] >= moves_on)
    return rec


def outside_range(h: float, r: Sequence[float], bar: float) -> int:
    """+1 if `h` lies above the range of `r` by more than `bar`, -1 below it by more than `bar`, else 0."""
    r = np.asarray(list(r), dtype=float)
    if h > r.max() + bar:
        return 1
    if h < r.min() - bar:
        return -1
    return 0


def the_orders(h: float, r: Sequence[float], bar: float, perm: Optional[Sequence[float]] = None) -> dict:
    """"The order's" on one quantity (the entry's class): the change on the hemibrain wiring (`h`) lies outside the
    range of the re-drawn wirings' changes (`r`) by more than `bar`, and the permuted units (`perm`: their changes on the
    hemibrain wiring at the coupling, None where none is read) do not show it: no draw lies outside the range by more
    than `bar` on the same side. Of record (open point 5) only where the permuted units were read ('orders'); beside,
    with the permuted control taken as not showing it where unread ('orders_vacuous'). 'nearer' (of record, open point
    6): the hemibrain wiring's change lowers the error (`h` < 0); beside, 'nearer_side': `h` below the range. Every
    quantity is an error (lower is nearer the flies). 'order_part': `h` minus the mean of `r`."""
    r = [float(x) for x in r]
    side = outside_range(h, r, bar)
    rec = dict(hemibrain=float(h), redrawn=r, redrawn_min=min(r), redrawn_max=max(r), bar=float(bar), outside=side,
               order_part=float(h - np.mean(r)), permuted_read=perm is not None)
    if perm is not None:
        p = [float(x) for x in perm]
        rec.update(permuted=p, permuted_show=bool(side != 0 and any(outside_range(x, r, bar) == side for x in p)),
                   permuted_within_bar_of_hemibrain=[bool(abs(h - x) <= bar) for x in p])
    else:
        rec.update(permuted=None, permuted_show=None, permuted_within_bar_of_hemibrain=None)
    rec['orders'] = bool(side != 0 and perm is not None and not rec['permuted_show'])
    rec['orders_vacuous'] = bool(side != 0 and not rec['permuted_show'])
    rec['nearer'] = None if h == 0 else bool(h < 0)
    rec['nearer_side'] = None if side == 0 else bool(side < 0)
    rec['directions_agree'] = None if side == 0 else bool(rec['nearer'] == rec['nearer_side'])
    return rec


def outcome_letter(identity_failed: bool, couplings: Mapping[str, Mapping], quantities: Sequence[str] = ORDER_QUANTITIES,
                   cls_key: str = 'cls', orders_key: str = 'orders', nearer_key: str = 'nearer') -> dict:
    """The entry's outcome, the first of (z), (a), (d), (b), (c) that applies, over the couplings (`couplings`: per
    coupling its class under `cls_key` from `coupling_class` and 'orders', per quantity of `quantities`, from
    `the_orders`): (z) an identity is not exact (the builder runs it with no olfsysm change, as ruled at 16:32);
    (a) a coupling is the order's (`orders_key`) and nearer the flies (`nearer_key`); (d) the order's and further from
    them; (b) a coupling does something; (c), the list's last, whenever no coupling is the order's or does something
    (ruled after the score, point 2: a coupling that moves on one to three wirings, 'between', gives values and no
    class). No letter while a coupling is not read. Returns dict(letter, why, carrying); (c) also
    'nothing_on_every_wiring' (every coupling's class 'nothing') and 'between' (the couplings classed 'between', which
    `why` names when there are any)."""
    if identity_failed:
        return dict(letter='z', why='an identity record is not exact', carrying=[])
    unread = [c for c, r in couplings.items() if r.get(cls_key) in (None, 'not read')]
    if unread:
        return dict(letter=None, why=f'couplings not read: {unread}', carrying=[])
    near, far = [], []
    for c, rec in couplings.items():
        for q in quantities:
            o = (rec.get('orders') or {}).get(q) or {}
            if o.get(orders_key):
                if o.get(nearer_key) is True:
                    near.append(f'{c}/{q}')
                elif o.get(nearer_key) is False:
                    far.append(f'{c}/{q}')
    if near:
        return dict(letter='a', why='', carrying=near, further_beside=far)
    if far:
        return dict(letter='d', why='', carrying=far)
    does = [c for c, r in couplings.items() if r[cls_key] == 'does something']
    if does:
        return dict(letter='b', why='', carrying=does)
    between = [c for c, r in couplings.items() if r[cls_key] == 'between']
    why = (f'{between} move on one to three of the wirings: values and no class (ruled after the score, point 2)'
           if between else '')
    return dict(letter='c', why=why, carrying=list(couplings),
                nothing_on_every_wiring=bool(all(r[cls_key] == 'nothing' for r in couplings.values())),
                between=between)


# ---------------------------------------------------------------------------
# the score's rulings' record (as E161's and E163's): the rulings of 16:32, the readings taken from E161's and E163's
# scores so that the three read alike, and the score's open points, which a planner rules on before the letter is final

SCORE_RULINGS_COPY = H.HERE / 'experiments' / 'E162_rulings.json'
SCORE_RULINGS_NAME = 'rulings.json'
SCORE_RULINGS_NOTES: Tuple[str, ...] = ('notes/E162_rulings.md', 'notes/E162_rulings_edits.md')
SCORE_PRECEDENT_NOTES: Tuple[str, ...] = ('notes/E161_rulings.md', 'notes/E161_rulings_edits.md',
                                          'notes/E163_rulings.md', 'notes/E163_rulings_edits.md')
SCORE_OPEN_POINTS_NAME = 'score_open_points.json'
# the first score's classes.json, score_open_points.json and rulings.json (04:33), kept as they stood, never rewritten
SCORE_BEFORE_RULING = 'score_before_ruling'
# the choices the entry and the rulings leave to the score: each with its alternatives, the one the code uses as the
# record, computed beside each other where cheap (score_open_points.json gives the letter under each), and how it was
# ruled after the score ('ruled')
OPEN_POINTS: Tuple[Dict[str, object], ...] = (
    dict(id=1, point="the co-response's reading in the classes ('nothing', 'does something', 'the order's') and the "
                     "letter",
         alternatives=['megamat/kc_soma alone, by E160\'s reading of record (E161\'s and E163\'s (c) and (d))',
                       'each of E161\'s CO_READINGS by itself (validation2/k, apl16/on, apl16/off)'],
         record="megamat/kc_soma alone; the other readings' classes and letters beside",
         ruled=("megamat's somata alone, as coded: the entry names one spread, at megamat's somata (E161's and E163's "
                "precedent); the APL16 panel with APL off is the family's by construction, and with APL on the family "
                "straddles the flies' mean and E160 read the absolute error inconsistent there; the other readings "
                "beside")),
    dict(id=2, point="'does something: a coupling moves either beyond that on four of the five wirings'",
         alternatives=['each quantity by itself: the megamat stage error beyond the bar on four or more wirings, or '
                       "the co-response's |error| beyond the family's spread on four or more, in either direction",
                       'the union: a wiring counts where either quantity moves',
                       "each quantity by itself, the wirings counted in one direction only"],
         record='each quantity by itself, in either direction',
         ruled=("accepted as coded: each quantity by itself, in either direction; the union and the one-direction "
                "count beside")),
    dict(id=3, point="a coupling that moves on one to three of the five wirings (neither 'nothing' nor 'does "
                     "something') when no coupling does something or is the order's",
         alternatives=['no letter: a planner is asked', "counted as 'nothing' for (c)"],
         record='no letter: a planner is asked',
         ruled=("values and no class: a coupling that moves on one to three wirings ('between') is recorded with its "
                "cells beyond a bar, and (c), the list's last outcome, applies wherever no coupling is the order's or "
                "does something")),
    dict(id=4, point="the quantity and bar of 'the order's'",
         alternatives=["either quantity: the megamat stage error with the bar (0.020), or the co-response's |error| at "
                       "megamat's somata with the family's spread there",
                       'the megamat stage error alone (the entry says "by more than the bar")',
                       "the co-response alone (the entry's 1 in 5 for the co-response)"],
         record='either quantity, each with its own bar',
         ruled=("accepted as coded: either quantity, each with its own bar, the co-response at megamat's somata")),
    dict(id=5, point="'the permuted units do not show it' at the couplings where part P read none (0.3, 3, the "
                     "largest), and what 'show it' means",
         alternatives=["the order's only at couplings 0 and 1, where the permuted units are read; elsewhere tabled as "
                       "outside the range with the control not read",
                       "elsewhere the order's without the control (taken as not showing it)",
                       "'show it' read as a draw's change within the bar of the hemibrain wiring's (beside, as "
                       "'permuted_within_bar_of_hemibrain')"],
         record=("at couplings 0 and 1 only; a draw shows it when its change on the hemibrain wiring lies outside the "
                 "re-drawn wirings' range by more than the bar on the same side"),
         ruled=("accepted as coded: of record at couplings 0 and 1; elsewhere a change outside the range is tabled "
                "with the control not read and returns to a planner (moot: none lies outside)")),
    dict(id=6, point="'nearer the flies' for (a) against (d)",
         alternatives=["the hemibrain wiring's change against its base lowers the error",
                       "the hemibrain wiring's change lies below the re-drawn wirings' range (the order's part lowers "
                       "the error)"],
         record="the hemibrain wiring's change against its base; where the two differ it is flagged",
         ruled=("accepted as coded: the hemibrain wiring's change against its base (the entry's (d), 'moves the model "
                "away'); moot")),
    dict(id=7, point="how much of the model's APL map is one pattern shared by all odors",
         alternatives=["E79's svd_shared on the odor x unit table of window means with APL on, each odor's mean kept "
                       "and removed",
                       "the same on the evoked part (the window mean minus the settled pre-odor level)",
                       "E79's rendered posterior-view maps over the calyx's APL nodes (units weighted by their nodes, "
                       "blurred): not computed"],
         record="both tabled; the evoked part beside the flies' in the write-up",
         ruled=("changed in one respect: both tables stay; the write-up sets the evoked part beside the flies' 88 to "
                "96 % (E79's maps are changes from a baseline), each odor's mean kept and removed, the window means "
                "beside")),
    dict(id=8, point="the co-responders by zone (the entry's part S)",
         alternatives=["not read: E160's part Z is not written (it waits on Tom)", 'the score waits for part Z'],
         record="not read; no class or letter depends on it; read from the saved runs when part Z is in",
         ruled=("accepted as coded: not read while E160's part Z waits on Tom; read from the saved runs later")),
    dict(id=9, point='a failed hold in the classes',
         alternatives=["as E139 and E161: any failed hold gives no gate class; a wiring with one counts as not moved",
                       'the wiring alone left out of every class'],
         record='as E139 and E161 (moot when no hold fails)',
         ruled=("accepted as coded: as E139 and E161 (none failed in 116 reads)")),
)
SCORE_RULINGS: Dict[str, object] = dict(
    source=("notes/E162_rulings.md, 'Before part U' (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
            "2026-12-03 16:19; ruled 16:32, before any arm was read), and its Section 5 edits, "
            "notes/E162_rulings_edits.md, of which two are for the score; the readings of E161's score (its rulings of "
            "16:37) and E163's (its rulings of 15:52) taken so that the three experiments read alike, as hal's session "
            "asked of its code subagent (2026-12-04); and the score's open points, ruled after the score "
            "('after_the_score')"),
    lock=("the lock stands byte for byte (sha256 a449c289...); its sha256 selects the reads; this record is never the "
          "lock; no class, outcome or threshold of the entry changes"),
    before_part_u={
        '1': ("each read starts from the family's saved run on its panel and wiring and is held at that run's own two "
              "counts (E161's point 2, E163's point 3), E136's read_targets beside; the hold E139's; with APL off the "
              "units act on nothing, so every read's threshold factor is 1 and its APL-off run is the family's (checked "
              "in every read)"),
        '2': ("the route around pyolfsysm's guard (pyolfsysm's units build, then the family's four unscaled APL weights "
              "set in place) is queue code, not an olfsysm change and not outcome (z); the weights' checks "
              "(built_vs_given, supports) recorded; the unit potentials integrated again are a reading"),
    },
    before_the_score=[
        "the entry's check at the largest coupling is read from part U's own megamat reads at 15.829; it gates nothing",
        "the APL-off rows (the APL16 panel with APL off among them) are tabled as the family's by construction",
    ],
    read_alike={
        'bar': ("megamat's spreads against E136's held-out half of record (0.020 on the megamat stage error), the "
                "spreads against all flies beside with the classes under them, a class that differs a near-tie "
                "(E161's point 3, E163's point 13); the bar's spreads checked against E139's classes.json to 1e-9"),
        'megamat': 'read against all its flies (E161, E163)',
        'holds': ("E139's rule (a bracket's bound, or a rate more than 0.5 % from its target); a wiring with a failed "
                  "hold counts as not moved, and an arm with any has no gate class (E161's point 1, E163's point 15)"),
        'coresponse': ("E160's hook of record (run_coresponse) on |error|, the family's spread the SD of its |error| "
                       "over its eight wirings; matched response rates beside through E160's part-M path, a class that "
                       "differs there a near-tie; (c) and (d) read at megamat's somata, validation2's baseline somata "
                       "and the APL16 readings beside (E161's point 1 of 16:37, E163's point 11)"),
        'letter': ("given again at matched response rates and under the all-flies spreads; a letter that differs is a "
                   "near-tie (rule 5); E160's (e), the co-response not usable by rule 2, named beside every letter"),
        'one_wiring': ("the permuted units, read on the hemibrain wiring only, give values and no class (E163's point "
                       "6)"),
        'record': ("this record, experiments/E162_rulings.json with the same bytes in results/, its sha256 in "
                   "classes.json and provenance_score.json (E161's edit 1, E163's edit 1)"),
    },
    open_points=list(OPEN_POINTS),
    after_the_score=dict(
        source=("notes/E162_rulings.md, 'After the score: the open points of part S' (planned by a Fable subagent, "
                "claude-fable-5-2, spawned from viki 2026-12-04 04:35; with the score's results in view, after every "
                "read and before the letter was taken as final), and its edits, notes/E162_rulings_edits.md, 'After the "
                "score'"),
        points={
            '1': "the co-response's reading in the classes (open point 1): megamat's somata alone, as coded",
            '2': ("a coupling that moves on one to three of the five wirings (open point 3): values and no class; (c), "
                  "the list's last outcome, applies where no coupling is the order's or does something; a class that "
                  "differs at matched response rates is a near-tie of that class and changes no letter (rule 5); the "
                  "co-response describes, and no letter is held back on one cell of it (rule 2)"),
            '3': ("the other seven open points accepted as coded, point 7 changed in one respect: both tables of the "
                  "APL maps stay, the evoked part set beside the flies' 88 to 96 % in the write-up"),
            '4': ("the letter: (c), nothing, by all three readings (of record, at matched response rates, under the "
                  "all-flies spreads), coupling 0.3 on P3 named beside it as a near-tie of its coupling's class; no "
                  "confirming read"),
        },
        supersedes=("the record of 2026-12-04 04:28 (file sha256 "
                    "622b786b3f21e5c21ec2190f4e03e51bd3d43af1ca0a280259b276ee1fc2c627, at 5842fe5), kept with the "
                    "first score's classes.json and score_open_points.json in results/E162_local_apl/"
                    "score_before_ruling/"),
    ),
)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def score_rulings_contents() -> dict:
    """The score's rulings' record: SCORE_RULINGS, the notes' sha256 as they stand when it is written (E162's and the
    precedents'), the lock's sha256 (its own, which selects the reads, and its file's)."""
    notes = {n: _sha256_file(H.shared_dir() / n) for n in SCORE_RULINGS_NOTES + SCORE_PRECEDENT_NOTES}
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, planner=RULINGS['planner'],
        ruled='2026-12-03 16:32, before part U; after the score (planned 2026-12-04 04:35)',
        rulings=SCORE_RULINGS, notes_sha256=notes, lock_sha256=require_lock(check_git=False)['sha256'],
        lock_file_sha256=_sha256_file(LOCK_COPY), host=_host(), time=_now(), commits=_commits()),
        default=_json_default))


def write_score_rulings() -> dict:
    """The score's rulings' record (`score_rulings_contents`), written to experiments/E162_rulings.json and
    results/E162_local_apl/rulings.json with the same bytes (never the lock); commit the first before the score."""
    rec = score_rulings_contents()
    txt = json.dumps(rec, indent=1, default=_json_default) + '\n'
    SCORE_RULINGS_COPY.write_text(txt)
    dst = out_dir() / SCORE_RULINGS_NAME
    tmp = dst.with_name(f'.{SCORE_RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, dst)
    return rec


def require_score_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record (as E161's and E163's): experiments/E162_rulings.json committed with no uncommitted
    change (unless not `check_git`), the same bytes as results/.../rulings.json, its rulings the code's SCORE_RULINGS,
    its lock the committed lock; PermissionError otherwise (ValueError for other rulings or another lock). Its sha256
    (of the file) in 'sha256'. The score refuses without it."""
    from kcq import stage_readings as R
    if not SCORE_RULINGS_COPY.exists():
        raise PermissionError(f'{SCORE_RULINGS_COPY.name}: no rulings record yet (--part rulings, then commit it)')
    if check_git and not R._committed(SCORE_RULINGS_COPY):
        raise PermissionError(f'{SCORE_RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / SCORE_RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != SCORE_RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from {SCORE_RULINGS_COPY.name}')
    rec = json.loads(SCORE_RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(SCORE_RULINGS)):
        raise ValueError("the code's SCORE_RULINGS differ from the committed record")
    if rec.get('lock_sha256') != require_lock(check_git=check_git)['sha256']:
        raise ValueError("the rulings' record is of another lock")
    rec['sha256'] = _sha256_file(SCORE_RULINGS_COPY)
    return rec


# ---------------------------------------------------------------------------
# the model-output archive's table of the reads (as E161's `write_variants`)

VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'thr_factor', 'apl_factor', 'at_bound_thr',
    'at_bound_apl', 'hold_n_sims', 'target_on', 'target_off', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off',
    'input_sha256')
# the model's keyword arguments a row takes from its lane's provenance (the point's info['kws'] in
# provenance_read_<host>_<lane>.json): the family's builder, the same for every read, and the units' coupling
VARIANT_KWS: Tuple[str, ...] = ('apl_unit_coupling', 'kc_kc_tau', 'multibouton_claws', 'n_spikes_for_response',
                                'one_row_per_claw', 'pn_claw_to_apl', 'prat_boutons', 'prat_claws',
                                'use_connectome_APL_weights')


def _provenance_kws() -> Dict[str, dict]:
    """Per read tag, the model's keyword arguments and the wiring's fit its lane recorded (every
    provenance_read_<host>_<lane>.json's points)."""
    out = {}
    for p in sorted(out_dir().glob('provenance_read_*.json')):
        for tag, pt in (_read_json(p).get('points') or {}).items():
            info = (pt or {}).get('info') or {}
            out[str(tag)] = dict(kws=info.get('kws') or {}, fit_folder=info.get('fit_folder'),
                                 fit_tag=info.get('fit_tag'))
    return out


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv (as E161's `write_variants`): one row per
    read the archive holds (`arch`, default archive_dir(); read/<tag>_run.json, written there by `save_read` from every
    host and lane). A row has the tag (the files' variant name), the arm, its coupling (name and value), the unit tables
    ('hemibrain', or a permuted draw), their sha256 and the number of units, the panel and wiring, the family's saved
    run the read started from, a description (kind), VARIANT_READ_COLUMNS from the tag's row of `reads_table` (the
    run's own record where the row lacks one), the model's keyword arguments and the wiring's fit from the lane's
    provenance (VARIANT_KWS, fit_folder, fit_tag), and where and when it ran. Each read's units (<tag>_units.json) and
    their potentials (<tag>_unit_potentials.parquet) are in the archive beside the run. Written to `out` (default
    variants.csv in out_dir()). A run with no row in the reads, or a tag twice, is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    kws = _provenance_kws()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]

        def get(c, default=None):
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                v = d.get(c, default)
            return v
        build = d.get('apl_unit_build') or {}
        r = dict(tag=tag, variant=tag, arm=get('arm'), coupling=get('coupling'), coupling_value=get('coupling_value'),
                 tables=get('tables'), tables_sha256=get('tables_sha256', build.get('tables_sha256')),
                 n_units=get('n_units', build.get('n_units')), panel=get('panel'), wiring=get('wiring'),
                 reading=d.get('reading', 'read'), model=d.get('model'), subdir='read', start_run=d.get('start_run'),
                 start_source=d.get('start_source'))
        r['kind'] = (f"APL as {r['n_units']} units ({r['tables']} unit tables) at coupling {r['coupling']} "
                     f"({r['coupling_value']}) in the best family, on the {r['panel']} input, wiring {r['wiring']}, at "
                     f"fixed scales from the family's saved run {r['start_run']}, both response rates held again at its "
                     "own counts (E139's hold)")
        for c in VARIANT_READ_COLUMNS:
            v = get(c)
            if v is None and c in VARIANT_PARAM_KEYS:
                v = (d.get('params') or {}).get(c)
            elif v is None and c.startswith('off_'):
                v = (d.get('params_off') or {}).get(c[len('off_'):])
            elif v is None and c in ('thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl', 'target_on',
                                     'target_off'):
                v = (d.get('hold') or {}).get(c)
            elif v is None and c == 'hold_n_sims':
                v = (d.get('hold') or {}).get('n_sims')
            r[c] = v
        k = kws.get(tag) or {}
        r.update({c: (k.get('kws') or {}).get(c) for c in VARIANT_KWS})
        r.update(fit_folder=k.get('fit_folder'), fit_tag=k.get('fit_tag'), host=get('host'), lane=get('lane'),
                 time=get('time'), lock_sha256=get('lock_sha256'), queue_commit=get('queue_commit'),
                 pyolfsysm_commit=get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])[:5]}')
    df.to_csv(Path(out) if out is not None else out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# part S, the score

def apl_off_of(name: str, reads: pd.DataFrame, wirings: Sequence[str], family_runs: Dict[Tuple[str, str], object]
               ) -> dict:
    """APL off, the family's (the rulings' point 1 and edit 2; E161's `apl_off_check` for E162's reads): every read of
    the arm on `wirings` has a threshold factor of exactly 1 and 0 differing APL-off counts and responses in its row, and
    its saved APL-off run differs in 0 entries from the family's saved run on that panel and wiring (E161's
    `start_point`, cached in `family_runs`). Returns dict(apl_off_is_family, n_reads, failures)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E161_kc_specific_gains as E161
    c, t = parse_arm(name)
    fails, n = [], 0
    for w in wirings:
        for panel in F.READ_PANELS:
            tag = read_tag(c, t, panel, w)
            r = reads[reads.tag == tag]
            run = load_variant_run(F.ReadPoint(name, panel, w, None))
            if not len(r) or run is None:
                fails.append(dict(tag=tag, why='read missing'))
                continue
            n += 1
            r = r.iloc[-1]
            if float(r.thr_factor) != 1.0 or int(r.apl_off_spike_counts_differ) or int(r.apl_off_responses_differ):
                fails.append(dict(tag=tag, why=f'row: threshold factor {float(r.thr_factor)!r}, differing '
                                               f'{int(r.apl_off_spike_counts_differ)} / {int(r.apl_off_responses_differ)}'))
            if (panel, w) not in family_runs:
                family_runs[(panel, w)] = E161.start_point(w, panel)[1]
            fam = family_runs[(panel, w)]
            d = {k: E161._differ(run.conditions['off'][k], fam.conditions['off'][k])
                 for k in ('spike_counts', 'responses')}
            if any(v != 0 for v in d.values()):
                fails.append(dict(tag=tag, why=f'APL off differs from the family: {d}'))
    return dict(apl_off_is_family=not fails, n_reads=n, failures=fails,
                note="the APL-off runs are the family's by construction (both APL output scales 0)")


def realism_of_reads(reads: pd.DataFrame, name: str) -> pd.DataFrame:
    """The entry's realism for every coupling from its reads' rows, per panel and wiring: the APL scales after the hold
    (and the hold's factor on the tied APL scales), the response rates with APL on and off against their targets, and
    the largest spike counts."""
    cols = ['panel', 'wiring', 'wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale', 'wAPLPN_scale', 'wKCKC_scale',
            'apl_factor', 'thr_factor', 'rate_on', 'frac_on_target', 'rate_off', 'frac_off_target', 'max_count_on',
            'max_count_off', 'hold_n_sims']
    r = reads[reads.arm == name]
    return r[[c for c in cols if c in r.columns]].assign(name=name).reset_index(drop=True)


def score_values(F, allv: Sequence[str], ws_of: Mapping[str, Sequence[str]], stages: Sequence[str]) -> dict:
    """The values the score is made of, as E161's and E163's scores read them (no simulation): for each name of `allv`
    (the family first, on all eight wirings), the megamat stages against all its flies on the measure and on every view
    (`mega`, `g_mega`, rows `mrows`), the held-out panels on both (`panels`, `pv`, `g_panels`, `g_pv`), the bar
    (megamat's spreads against E136's held-out half, on the measure and in the guard, checked against E139's
    classes.json to 1e-9) with the spreads against all flies beside, the APL16 rows and the APL effect through the
    calibrated readout per wiring (`apl`, `eff`, `parts`) and the realism flags."""
    from experiments import E139_normalization_ladder as E139
    mrows, mega, g_mega = [], {}, {}
    for v in allv:
        sc = F.score_megamat(v, stages, None, ws_of[v])
        if sc is None:
            continue
        mega[v] = F.megamat_values(sc, stages, ws_of[v])
        for w, x in mega[v].items():
            mrows.append(dict(name=v, half='all', wiring=w, **x))
        mrows.append(dict(name=v, half='all', wiring='common', stage=sc['stage_error'],
                          downstream=sc.get('stage_error_downstream', np.nan), **{s: sc[f'{s}_error'] for s in stages}))
        gs = F.score_megamat(v, stages, None, ws_of[v], views=None)
        if gs is not None:
            g_mega[v] = F.megamat_values(gs, stages, ws_of[v])
    prow = [F.score_panels(v, wirings=ws_of[v]) for v in allv]
    panels = pd.concat([p for p in prow if len(p)], ignore_index=True) if any(len(p) for p in prow) else pd.DataFrame()
    pv = {v: F.panel_values(panels, v) for v in allv}
    g_rows = [F.score_panels(v, views=None, wirings=ws_of[v]) for v in allv]
    g_panels = pd.concat([p for p in g_rows if len(p)], ignore_index=True) if any(len(p) for p in g_rows) \
        else pd.DataFrame()
    g_pv = {v: F.panel_values(g_panels, v) for v in allv}

    def mega_spreads(vals):
        return dict(stage=F._sd(x['stage'] for x in vals.values()),
                    downstream=F._sd(x['downstream'] for x in vals.values()),
                    **{s: F._sd(x[s] for x in vals.values()) for s in stages})
    held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS), stages, F.WIRINGS)
    g_held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS, views=None), stages, F.WIRINGS)
    spreads, g_spreads = mega_spreads(held), mega_spreads(g_held)
    spreads_all, g_spreads_all = mega_spreads(mega.get(F.FAMILY, {})), mega_spreads(g_mega.get(F.FAMILY, {}))
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        spreads[k] = spreads_all[k] = F._sd(pv[F.FAMILY].get(key, {}).values())
        g_spreads[k] = g_spreads_all[k] = F._sd(g_pv[F.FAMILY].get(key, {}).values())
    e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    bar_check = {}
    for lab, mine, theirs in (('measure', spreads, e139.get('spreads') or {}),
                              ('guard', g_spreads, (e139.get('beside') or {}).get('spreads_all_views') or {})):
        for k, x in theirs.items():
            if k in mine:
                bar_check[f'{lab}/{k}'] = abs(float(mine[k]) - float(x))
    bad = {k: d for k, d in bar_check.items() if not d <= 1e-9}
    if bad:
        raise RuntimeError(f"the bar's spreads differ from E139's classes.json by more than 1e-9: {bad}")
    apl_rows, eff, parts = [], [], {}
    for v in allv:
        r = F.apl16_rows(v)
        if len(r):
            apl_rows.append(r[r.wiring.isin(list(ws_of[v]))].assign(name=v))
        parts[v] = {}
        for w in ws_of[v]:
            run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
            if run is not None:
                parts[v][w] = E139.apl_effect_parts(E139.run_outputs(run))
                eff.append(dict(name=v, wiring=w, **parts[v][w]))
    apl = pd.concat(apl_rows, ignore_index=True) if apl_rows else pd.DataFrame()
    realism = {v: F.realism_of(apl[apl.name == v]) if len(apl) else {} for v in allv}
    return dict(mrows=mrows, mega=mega, g_mega=g_mega, panels=panels, pv=pv, g_panels=g_panels, g_pv=g_pv,
                spreads=spreads, g_spreads=g_spreads, spreads_all=spreads_all, g_spreads_all=g_spreads_all,
                bar_check=bar_check, apl=apl, eff=pd.DataFrame(eff), parts=parts, realism=realism)


def change_rows(F, names: Sequence[str], ws_of: Mapping[str, Sequence[str]], V: Mapping, co_ch: Mapping) -> pd.DataFrame:
    """Every arm's change against the family on each of its wirings, one row per quantity and wiring: the megamat stage
    error and each stage's population error (strength by odor, all flies), the held-out panels' KC somata (strength,
    and every view beside), the co-response's |error| at each reading (of record and at matched rates), beside its
    signed error ('coresponse_signed_<value>/<reading>', classing nothing) and the APL effect's calibrated pattern
    parts. Columns name, coupling, tables, quantity, wiring, group ('hemibrain' or
    'redrawn'), value, family, change."""
    from experiments import E139_normalization_ladder as E139
    fam = F.FAMILY
    rows = []

    def add(v, q, w, a, b):
        c, t = parse_arm(v)
        rows.append(dict(name=v, coupling=c, tables=t, quantity=q, wiring=w,
                         group='hemibrain' if w == HEMIBRAIN else 'redrawn', value=a, family=b,
                         change=a - b if a is not None and b is not None else np.nan))
    for v in names:
        for w in ws_of[v]:
            m, f = V['mega'].get(v, {}).get(w), V['mega'].get(fam, {}).get(w)
            if m and f:
                for k in ('stage', 'downstream', *F.LOSS_STAGES):
                    add(v, f'megamat/{k}', w, m[k], f[k])
            g, gf = V['g_mega'].get(v, {}).get(w), V['g_mega'].get(fam, {}).get(w)
            if g and gf:
                for k in ('stage', *F.LOSS_STAGES):
                    add(v, f'megamat_all_views/{k}', w, g[k], gf[k])
            for lab, pv in (('panel', V['pv']), ('panel_all_views', V['g_pv'])):
                for key in F.SCORED_PANELS:
                    a, b = pv.get(v, {}).get(key, {}).get(w), pv.get(fam, {}).get(key, {}).get(w)
                    if a is not None and b is not None:
                        add(v, f"{lab}/{'/'.join(key)}", w, a, b)
            for val, d in co_ch.get(v, {}).items():
                for reading, rec in d.items():
                    if w in rec['changes']:
                        add(v, f'coresponse_abs_{val}/{reading}', w, rec['arm_abs'][w], rec['family_abs'][w])
                    if w in rec.get('signed_changes', {}):
                        add(v, f'coresponse_signed_{val}/{reading}', w, rec['arm_signed'][w], rec['family_signed'][w])
            pa, pf = V['parts'].get(v, {}).get(w), V['parts'].get(fam, {}).get(w)
            if pa and pf:
                for k in ['mean_effect', *[f'{t}_{s}' for t in E139.PRICE_TARGETS for s in ('loss', 'pattern')]]:
                    add(v, f'apl_effect/{k}', w, pa[k], pf[k])
    return pd.DataFrame(rows)


def group_summary(ch: pd.DataFrame) -> pd.DataFrame:
    """Per arm and quantity: the change on the hemibrain wiring, the re-drawn wirings' mean, range and SD, the mean over
    all the arm's wirings, and the order's part (the hemibrain wiring's change minus the re-drawn wirings' mean)."""
    rows = []
    for (v, q), g in ch.groupby(['name', 'quantity'], sort=False):
        h = g[g.group == 'hemibrain'].change
        r = g[g.group == 'redrawn'].change
        rows.append(dict(name=v, quantity=q, n_wirings=len(g), mean=float(g.change.mean()),
                         hemibrain=float(h.iloc[0]) if len(h) else np.nan,
                         redrawn_mean=float(r.mean()) if len(r) else np.nan,
                         redrawn_min=float(r.min()) if len(r) else np.nan,
                         redrawn_max=float(r.max()) if len(r) else np.nan,
                         redrawn_sd=float(r.std(ddof=1)) if len(r) > 1 else np.nan,
                         order_part=float(h.iloc[0] - r.mean()) if len(h) and len(r) else np.nan))
    return pd.DataFrame(rows)


def part_score() -> dict:
    """Part S, the score (the rulings' record required, `require_score_rulings`; its sha256 in classes.json and
    provenance_score.json), at fixed scales with nothing fitted: every arm read on all four panels (part U's five
    couplings on U_WIRINGS, part P's permuted units on the hemibrain wiring) through E136's score functions as a
    registered variant (`register`) against the unrefitted family on the same wiring and flies, megamat against all its
    flies (`score_values`):
    - the gate, as scored in E139 over the five wirings together (E136's `classify` with `wirings=U_WIRINGS`, the bar
      of record and, beside, the all-flies spreads; a class that differs a near-tie); no gate class with a failed hold
      or an APL-off run that is not the family's (`apl_off_of`);
    - the co-response (E163's `coresponse_table`: E160's hook of record at E161's CO_READINGS with matched response
      rates beside), its changes of |error| (`coresponse_changes`);
    - the entry's classes per coupling (`coupling_class`: 'nothing', 'does something', 'between') and "the order's"
      (`the_orders`, on the megamat stage error and the co-response at megamat's somata, with part P's draws at
      couplings 0 and 1); the letter (`outcome_letter`) of record, at matched rates and under the all-flies spreads (a
      differing letter a near-tie), and under every alternative of the open points (score_open_points.json);
    - beside: every quantity's change on the hemibrain wiring and on the re-drawn ones, the order's part
      (score_changes.csv, score_order.csv), the permuted units against the hemibrain's units on the hemibrain wiring,
      the entry's check at the largest coupling, the APL-effect statistics (a held-out description), the realism bands
      and the APL scales, largest counts and the units' potentials' spread, the APL map's shared part (`map_row`), and
      the zones (not read: E160's part Z is not written).
    Writes score_megamat.csv, score_panels.csv, score_panels_all_views.csv, score_apl16.csv, score_apl_effect.csv,
    score_coresponse.csv, score_changes.csv, score_order.csv, score_realism.csv, score_apl_maps.csv, classes.json,
    score_open_points.json and provenance_score.json."""
    from experiments import E161_kc_specific_gains as E161
    from experiments import E163_claw_forms as E163
    from kcq import stage_readings as R
    t0 = time.time()
    rul = require_score_rulings()
    lock = require_lock()
    reads = lock_reads()
    wanted = u_arms() + p_arms()
    ws_of = {v: arm_wirings(v, reads) for v in wanted}
    names = [v for v in wanted if ws_of[v]]
    with E161._family_module() as F:
        gate = F.require_gate()
        cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
        bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
        if bad:
            raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
        stages = tuple(F.LOSS_STAGES)
        register(F, names)
        fam = F.FAMILY
        ws_of[fam] = tuple(F.WIRINGS)
        allv = [fam, *names]
        V = score_values(F, allv, ws_of, stages)
        mega, pv, spreads, spreads_all = V['mega'], V['pv'], V['spreads'], V['spreads_all']
        guard = dict(mega=V['g_mega'], panels=V['g_pv'], spreads=V['g_spreads'])
        guard_all = dict(guard, spreads=V['g_spreads_all'])
        co, co_status = E163.coresponse_table(F, allv, ws_of)
        co_ch = {v: {val: coresponse_changes(co, v, fam, val, fl, ws_of[v])
                     for val, fl in (('error', 'flies_max_error'), ('matched_error', 'matched_flies_max_error'))}
                 for v in names}
        ch = change_rows(F, names, ws_of, V, co_ch)
        summ = group_summary(ch)
        # the holds, APL off, the gate (as scored in E139 over the five wirings), per arm
        family_runs: Dict[Tuple[str, str], object] = {}
        arms = {}
        for v in names:
            c, t = parse_arm(v)
            failed = E161.holds_failed(v, reads, F.HOLD_TOL)
            fw = E163.failed_wirings(failed)
            rec = dict(name=v, coupling=c, coupling_value=coupling_value(c), tables=t, wirings=list(ws_of[v]),
                       holds_failed=failed, failed_wirings=sorted(fw))
            rec['apl_off'] = apl_off_of(v, reads, ws_of[v], family_runs)
            rec['apl_off_is_family'] = rec['apl_off']['apl_off_is_family']
            if t == 'hemibrain' and v in mega:
                g8 = F.classify(v, stages, mega, pv, spreads, V['realism'], {}, None, guard, wirings=U_WIRINGS)
                b8 = F.classify(v, stages, mega, pv, spreads_all, V['realism'], {}, None, guard_all, wirings=U_WIRINGS)
                for g in (g8, b8):
                    if failed:
                        g['reasons'].append('a hold fails: ' + ', '.join(failed))
                        g['cls'] = 'no class'
                    if rec['apl_off_is_family'] is False:
                        g['reasons'].append("APL off is not the family's: the builder's, for a planner")
                        g['cls'] = 'no class'
                rec.update(gate=g8, gate_cls=g8['cls'], gate_all_flies_spreads=dict(cls=b8['cls'], record=b8),
                           gate_near_tie=bool(g8['cls'] != b8['cls']))
            else:
                rec.update(gate=None, gate_cls=None, why_no_class=("read on the hemibrain wiring only: one wiring gives "
                                                                   "values and no class (E163's point 6)"))
            rec['coresponse'] = co_ch[v]['error']
            rec['coresponse_matched'] = co_ch[v]['matched_error']
            rec['realism_flags'] = {w: f for w, f in V['realism'].get(v, {}).items() if f}
            arms[v] = rec
        # the entry's classes and "the order's", per coupling, under each reading
        fail_of = {v: set(arms[v]['failed_wirings']) for v in names}

        def stage_changes(v):
            return {w: mega[v][w]['stage'] - mega[fam][w]['stage'] for w in ws_of[v] if v in mega and w in mega[fam]}

        def co_changes(v, val, reading):
            d = co_ch.get(v, {}).get(val, {}).get(reading) or {}
            return d.get('changes', {}), d.get('spread', np.nan)

        def couplings_under(bar: float, val: str = 'error', reading: str = CO_RECORD) -> Dict[str, dict]:
            out = {}
            for c in COUPLINGS:
                v = arm_name(c)
                if v not in names or v not in mega:
                    out[c] = dict(cls='not read', cls_union='not read', cls_same_direction='not read')
                    continue
                sc = stage_changes(v)
                cc, sp = co_changes(v, val, reading)
                rec = coupling_class(sc, cc, bar, sp, fail_of[v])
                rec['gate_cls'] = arms[v]['gate_cls']
                if rec['cls'] == 'not read':
                    out[c] = rec
                    continue
                perms = [arm_name(c, f'perm{s}') for s in PERM_SEEDS] if c in PERM_COUPLINGS else []
                perms = [p for p in perms if p in names and p in mega]
                p_st = [mega[p][HEMIBRAIN]['stage'] - mega[fam][HEMIBRAIN]['stage'] for p in perms] or None
                p_co = [co_changes(p, val, reading)[0].get(HEMIBRAIN, np.nan) for p in perms] or None
                rec['orders'] = dict(
                    stage=the_orders(sc[HEMIBRAIN], [sc[w] for w in REDRAWN], bar, p_st),
                    coresponse=the_orders(cc[HEMIBRAIN], [cc[w] for w in REDRAWN], sp, p_co))
                rec['permuted_arms'] = perms
                out[c] = rec
            return out
        idents = {w: _read_json(identity_path(w)) for w in U_WIRINGS}
        identity_failed = any(r.get('exact') is not True or r.get('lock_sha256') != lock['sha256']
                              for r in idents.values())
        readings = dict(record=couplings_under(spreads['stage']),
                        matched=couplings_under(spreads['stage'], 'matched_error'),
                        all_flies_spreads=couplings_under(spreads_all['stage']))
        letters = {k: outcome_letter(identity_failed, x) for k, x in readings.items()}
        rec_letter = dict(letters['record'], letter_matched=letters['matched']['letter'],
                          letter_all_flies_spreads=letters['all_flies_spreads']['letter'],
                          letter_near_tie=bool(len({x['letter'] for x in letters.values()}) > 1), readings=letters,
                          between_by_reading={k: {c: xs[c].get('cells_beyond') for c in letters[k].get('between') or []}
                                              for k, xs in readings.items()},
                          class_near_ties={c: {k: xs[c].get('cls') for k, xs in readings.items()} for c in COUPLINGS
                                           if len({xs[c].get('cls') for xs in readings.values()}) > 1},
                          rule_2=("E160 read the co-response not usable by rule 2 (its (e)): named beside every letter; "
                                  "it describes, and no letter is held back on one cell of it (ruled after the score, "
                                  "point 2)"))
        waits = []
        if co_status != 'read':
            waits.append(f'the co-response is not read ({co_status})')
        missing = [v for v in wanted if v not in names]
        if missing:
            waits.append(f'arms not read on all four panels of their wirings: {missing}')
        if waits:
            rec_letter.update(letter=None, why='; '.join(waits))
        fco = co[co.name == fam] if len(co) else co
        co_family_spreads = {val: {str(r): dict(abs=float(g[val].abs().std(ddof=1)), signed=float(g[val].std(ddof=1)),
                                                n_wirings=int(len(g)))
                                   for r, g in fco.groupby('reading', sort=False)}
                             for val in ('error', 'matched_error') if len(fco) and val in fco.columns}
        # the open points: the letter under every alternative (score_open_points.json), now under the ruled letter;
        # the letters that were in view when they were ruled are the first score's (score_before_ruling/)
        rd = readings['record']
        by_reading = {r: couplings_under(spreads['stage'], 'error', r) for r in E161.CO_READINGS}
        by_reading_brief = {r: {c: {k: x.get(k) for k in ('cls', 'n_stage_moved', 'n_co_moved', 'co_spread',
                                                           'co_changes')}
                                for c, x in xs.items()} for r, xs in by_reading.items()}
        alt = {
            '1': {r: outcome_letter(identity_failed, xs)['letter'] for r, xs in by_reading.items()},
            '2': {k: outcome_letter(identity_failed, rd, cls_key=k)['letter']
                  for k in ('cls', 'cls_union', 'cls_same_direction')},
            '3': dict(record=letters['record']['letter'],
                      between_as_nothing=outcome_letter(identity_failed, {
                          c: dict(r, cls='nothing' if r.get('cls') == 'between' else r.get('cls'))
                          for c, r in rd.items()})['letter']),
            '4': {'either': letters['record']['letter'],
                  'stage': outcome_letter(identity_failed, rd, quantities=('stage',))['letter'],
                  'coresponse': outcome_letter(identity_failed, rd, quantities=('coresponse',))['letter']},
            '5': {'record': letters['record']['letter'],
                  'vacuous': outcome_letter(identity_failed, rd, orders_key='orders_vacuous')['letter']},
            '6': {'hemibrain': letters['record']['letter'],
                  'side': outcome_letter(identity_failed, rd, nearer_key='nearer_side')['letter']},
        }
        open_points = []
        for op in OPEN_POINTS:
            k = str(op['id'])
            x = dict(op)
            if k in alt:
                x['letters'] = alt[k]
                x['changes_the_letter'] = bool(len({v for v in alt[k].values()}) > 1)
            else:
                x['letters'] = None
                x['changes_the_letter'] = False
            open_points.append(x)
        # beside: the permuted units against the hemibrain's units on the hemibrain wiring (the signed co-response of
        # edit 7 after the score stays in score_changes.csv and score_order.csv only)
        perm_side = []
        for p in [v for v in names if parse_arm(v)[1] != 'hemibrain']:
            c, _ = parse_arm(p)
            u = arm_name(c)
            for q in sorted(q for q in set(ch[ch.name == p].quantity) if not q.startswith('coresponse_signed_')):
                a = ch[(ch.name == p) & (ch.quantity == q) & (ch.wiring == HEMIBRAIN)].change
                b = ch[(ch.name == u) & (ch.quantity == q) & (ch.wiring == HEMIBRAIN)].change
                s = summ[(summ.name == u) & (summ.quantity == q)]
                perm_side.append(dict(name=p, units=u, quantity=q, permuted_change=float(a.iloc[0]) if len(a) else np.nan,
                                      hemibrain_units_change=float(b.iloc[0]) if len(b) else np.nan,
                                      redrawn_min=float(s.redrawn_min.iloc[0]) if len(s) else np.nan,
                                      redrawn_max=float(s.redrawn_max.iloc[0]) if len(s) else np.nan))
        perm_side = pd.DataFrame(perm_side)
        # beside: the entry's check at the largest coupling (part U's own megamat reads at the largest; gates nothing)
        vmax = arm_name('max')
        mc = stage_changes(vmax) if vmax in mega else {}
        max_check = dict(coupling=coupling_value('max'), changes=mc, bar=spreads['stage'],
                         within={w: bool(abs(x) <= spreads['stage']) for w, x in mc.items()},
                         all_within=bool(mc) and all(abs(x) <= spreads['stage'] for x in mc.values()),
                         gates='nothing (the rulings\' edits: read from part U\'s own reads; if it fails, the ladder\'s '
                               'top is not the single APL)')
        # beside: realism, the APL scales, the largest counts, the units' potentials and the APL maps
        real_rows = pd.concat([realism_of_reads(reads, v) for v in names], ignore_index=True) if names \
            else pd.DataFrame()
        map_rows = []
        for v in names:
            c, t = parse_arm(v)
            for w in ws_of[v]:
                for panel in F.READ_PANELS:
                    pth = out_dir() / 'unit_potentials' / f'{read_tag(c, t, panel, w)}.parquet'
                    if pth.exists():
                        map_rows.append(dict(name=v, coupling=c, tables=t, panel=panel, wiring=w,
                                             **map_row(pd.read_parquet(pth))))
        maps = pd.DataFrame(map_rows)
        apl = V['apl']
        realism_beside = {}
        if len(apl):
            for v in allv:
                a = apl[apl.name == v]
                if len(a):
                    realism_beside[v] = {k: float(a[k].mean()) for k in ('rate_on', 'rate_off', 'rate_ratio',
                                                                         'rate_rho_on', 'rate_rho_off', 'opk_on_tv',
                                                                         'opk_off_tv') if k in a.columns}
                    realism_beside[v]['flagged'] = {str(r.wiring): r.realism_flag for r in a.itertuples()
                                                    if isinstance(r.realism_flag, str) and r.realism_flag}
            # the family on the arms' own wirings, so that its means compare like for like
            a = apl[apl.name == fam]
            for lab, ws in ((f'{fam}@U', U_WIRINGS), (f'{fam}@{HEMIBRAIN}', (HEMIBRAIN,))):
                b = a[a.wiring.astype(str).isin(ws)]
                if len(b):
                    realism_beside[lab] = {k: float(b[k].mean()) for k in ('rate_on', 'rate_off', 'rate_ratio',
                                                                           'rate_rho_on', 'rate_rho_off', 'opk_on_tv',
                                                                           'opk_off_tv') if k in b.columns}
        # the APL-off rows of the arms whose check holds: the family's by construction
        fam_off = [v for v in names if arms[v].get('apl_off_is_family') is True]
        for tab in (V['panels'], V['g_panels']):
            if len(tab) and 'condition' in tab.columns:
                tab['apl_off_family_by_construction'] = tab['arm'].isin(fam_off) & (tab['condition'] == 'off')
        zones = dict(status='not read', why=("E160's part Z (experiments/E160_calyx_zones.py) is not written: it waits "
                                             "on Tom; no class or letter depends on it (open point 8)"))
        pd.DataFrame(V['mrows']).to_csv(out_dir() / 'score_megamat.csv', index=False)
        V['panels'].to_csv(out_dir() / 'score_panels.csv', index=False)
        V['g_panels'].to_csv(out_dir() / 'score_panels_all_views.csv', index=False)
        apl.to_csv(out_dir() / 'score_apl16.csv', index=False)
        V['eff'].to_csv(out_dir() / 'score_apl_effect.csv', index=False)
        co.to_csv(out_dir() / 'score_coresponse.csv', index=False)
        ch.to_csv(out_dir() / 'score_changes.csv', index=False)
        summ.to_csv(out_dir() / 'score_order.csv', index=False)
        perm_side.to_csv(out_dir() / 'score_permuted.csv', index=False)
        real_rows.to_csv(out_dir() / 'score_realism.csv', index=False)
        maps.to_csv(out_dir() / 'score_apl_maps.csv', index=False)
        out = dict(stages=list(stages), measure=F.MEASURE, stage_classes=cl, arms=names, reference=fam,
                   wirings=dict(U=list(U_WIRINGS), hemibrain=HEMIBRAIN, redrawn=list(REDRAWN)),
                   letter=rec_letter, couplings=readings['record'], couplings_matched=readings['matched'],
                   couplings_all_flies_spreads=readings['all_flies_spreads'],
                   couplings_by_coresponse_reading=by_reading_brief, coresponse_family_spreads=co_family_spreads,
                   arms_detail=arms,
                   identities={w: r.get('exact') for w, r in idents.items()}, max_coupling_check=max_check,
                   realism=realism_beside, zones=zones, coresponse_status=co_status, spreads=spreads,
                   spreads_all_views=V['g_spreads'], spreads_all_flies=spreads_all,
                   spreads_all_flies_all_views=V['g_spreads_all'], spreads_bar_check_e139=V['bar_check'],
                   open_points=[dict(id=x['id'], record=x['record'], ruled=x.get('ruled'),
                                     changes_the_letter=x['changes_the_letter']) for x in open_points],
                   lock_sha256=lock['sha256'], lock_file_sha256=_sha256_file(LOCK_COPY), rulings_sha256=rul['sha256'],
                   time=_now(), host=_host())
        _write_json(out_dir() / 'classes.json', out)
        before = _read_json(out_dir() / SCORE_BEFORE_RULING / SCORE_OPEN_POINTS_NAME)
        in_view = {str(x['id']): x.get('letters') for x in before.get('open_points') or []}
        for x in open_points:
            x['letters_in_view'] = in_view.get(str(x['id']))
        _write_json(out_dir() / SCORE_OPEN_POINTS_NAME, dict(
            experiment=EXPERIMENT, status='ruled after the score', ruled=SCORE_RULINGS['after_the_score']['source'],
            letter_of_record=rec_letter['letter'], open_points=open_points,
            first_score=dict(folder=f'{SCORE_BEFORE_RULING}/', letter_of_record=before.get('letter_of_record'),
                             rulings_sha256=before.get('rulings_sha256'),
                             note=("the letters under each alternative as they were in view when the points were ruled "
                                   "('letters_in_view'); 'letters' are under the ruled letter's rule")),
            rulings_sha256=rul['sha256'], lock_sha256=lock['sha256'], time=_now(), host=_host(), **_commits()))
        _write_json(out_dir() / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock=lock['sha256'], lock_file_sha256=_sha256_file(LOCK_COPY),
            rulings=rul['sha256'], stage_lock=R.require_lock().get('sha256'), gate_measure=gate['gate'].get('measure'),
            e160_lock=(E161.require_e160_lock() or {}).get('sha256') if co_status == 'read' else None,
            seconds=round(time.time() - t0, 1), host=_host(), time=_now(), arms=names, **_commits()))
    return dict(letter=rec_letter['letter'], why=rec_letter['why'], near_tie=rec_letter['letter_near_tie'],
                letters={k: x['letter'] for k, x in letters.items()},
                classes={c: (r.get('cls'), r.get('gate_cls')) for c, r in readings['record'].items()})


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'check', 'identity', 'identity-family', 'read', 'rulings', 'score', 'variants'))
    ap.add_argument('--set', default='U', choices=('U', 'P'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--wirings', nargs='+', default=['real'],
                    help="identity: the wirings to check (a lane runs a wiring's own before its reads)")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f'E162 lock written ({rec["sha256"][:12]}): commit {LOCK_COPY.relative_to(H.HERE)}', flush=True)
    elif a.part == 'check':
        rec = builder_check()
        print(json.dumps({k: v['answer'] for k, v in rec['answers'].items()}, indent=1), flush=True)
    elif a.part == 'identity':
        recs = part_identity(a.wirings)
        for w, rec in recs.items():
            print(f"E162 identity on {w}: exact {rec['exact']}, units' reading as olfsysm's "
                  f"{rec['units_reading_matches_olfsysm']}, {rec['seconds']:.0f} s", flush=True)
    elif a.part == 'identity-family':
        rec = part_identity_family(a.wirings)
        print(f"E162 identity: exact {rec['exact']}, units' reading as olfsysm's {rec['units_reading_matches_olfsysm']}, "
              f"{rec['seconds']:.0f} s", flush=True)
    elif a.part == 'read':
        part_read(a.lane, a.set, a.reverse, a.reclaim)
    elif a.part == 'variants':
        df = write_variants()
        print(f'E162 variants: {len(df)} reads -> {out_dir() / "variants.csv"}', flush=True)
    elif a.part == 'rulings':
        rec = write_score_rulings()
        print(f"E162 rulings: {SCORE_RULINGS_COPY} and {out_dir() / SCORE_RULINGS_NAME} (notes {rec['notes_sha256']}); "
              'commit it', flush=True)
    else:
        print(json.dumps(part_score(), indent=1, default=_json_default), flush=True)


if __name__ == '__main__':
    main()

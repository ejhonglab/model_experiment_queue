#!/usr/bin/env python3
"""E203, parts A and V, beside: the APL16 somata on the 13 odors at matched concentrations and validation2's sets i and
j on their own odors, for the four settings at 3141 against the family at the flies' pulses (experiment_priorities.md,
E203, "Definitions": "The other panels, for the four settings at 3141"; Design, parts A and V; outcomes (f) and (g);
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56; the planner's text in
notes/E203_entry_planner.md; parts A and V taken by disco 2026-12-21 21:24; code by disco's Opus code subagent).

Saved runs only: no simulation, no fit, no search and no model run. The interface is
experiments/E203_guard_readings.py's (viki's; its docstring, "Parts A and V"): `part_a(lock, log=print)` and
`part_v(lock, log=print)` write results/E203_guard_readings/part_a.csv and part_v.csv through its `write_csv`, one row
per (setting, panel, condition, wiring) with its OTHER_PANEL_COLUMNS. Both refuse to run unless its
`require_lock(final=True)` returns the committed final lock: no error under a reading other than the one of record is
read before E203's lock is committed and final.

The saved runs (`SOURCES`): the APL16 input at 2 s and validation2 at 3 s, on the eight wirings, as E181's and E198's
registrations hold them with E136's score functions: the family at the flies' pulses 'E175:family@record' (E175's
archive), the cell at 3141 'E178:BK-a3141-g1@record' (E178's), its depletions at 0.01 and 0.03
'E181:BK-a3141-g1-dep0.01@record' and '...-dep0.03@record' (E181's), and its accommodation
'E198:BK-a3141-g1-a500t@record' (E198's part P on S and the panels, E181's step 1 on T; E198's `load_arm_run`).

Part A, the APL16 somata on the 13 odors at matched concentrations (APL16_MATCHED_ODORS: megamat's 12 and B-myr; paa,
euc and -aPine left out), with APL on and with APL off: each run's KC somata read as E136's `score_panels` reads them
(kcq.stage_readings' `read_run` with E134's lock, the flies' FlyCache and E136's seed index of the wiring: the curve,
the criterion and the trial noise of record), then the flies' reference and the model's views on the 13 odors only
(kcq.population_fit's `fly_reference` and `wirings_as_flies`, strength by odor, the measure in force); the same reads on
the 16 odors of record must return E181's and E198's score_panels.csv errors within RECORD_TOL on every wiring, or it
stops (an error of the path). One thing changes between the record and part A, the odors scored: "Part A scores the
APL16 somata on the 13; the curve of record is set on all 16, so paa, euc and -aPine still enter through the curve"
(CURVE_NOTE, in part_a.json beside H.APPROX_CONC_NOTE; the rulings, notes/E203_rulings.md section 2, D1 and D8).

Part V, validation2's sets i and j on their own odors (E151's SETS_OF_FLIES), each by E199's reader (`set_reading`:
E151's `read_population` with the set's flies, `set_reference` of the set on its own odors, the strength view's error;
E193's `sets_ij` form), the setting against the family on the eight wirings. Its runs, read as of record on validation2
(`v2_record_errors`: E136's `score_panels`' reading of the panel), must first return E181's and E198's errors within
RECORD_TOL on every wiring, or it stops (the rulings, section 2: part A's identity added to part V); the family's
errors by E199's reader must repeat beside every setting within FAMILY_TOL.

The settings (the rulings, D4 and D5): the settings at 3141 that the final lock names, each read under its name in
SOURCES (accommodation under E198's); a setting whose arm in the lock is not its saved runs' arm stops the part, since
a part reads only what the lock names.

Both: per setting, panel and condition, each wiring's error, the family's on the same wiring, the change, the spread
(`spread_of` of the family's errors over its eight wirings under the same reading) and whether the setting is worse of
record there (`of_record_worse`: `is_worse` of its errors of record against the family's, with the family's spread of
record, from E181's and E198's score_panels.csv on the measure: 'apl16/apl16/on' and '/off' for part A,
'validation2/validation2/on' for part V: the same rule, T and the eight wirings, on both sides; the rulings, D2). The
record's own T-only flag (`worse_of_record_t`: beyond the spread on T only, as E181's and E198's classes read a panel)
is kept beside it in the json ('record_flags', each group's 'of_record_worse_t'), and the groups where the two differ
are listed ('record_flags_differ') for the note. The score reads both files through `other_panels_rows` and
`other_panel_letters` (viki's): (f) a setting worse of record on 'apl16/apl16/on' or '/off' and not `is_worse` on the
matched odors; (g) worse of record on validation2, both sets read, and `is_worse` on neither set (one set returning is a
near-tie, listed; a set E199's reader drops has no rows, and gives (g) no say for that setting).

Outputs: results/E203_guard_readings/part_a.csv and part_v.csv (through `G.write_csv`), with part_a.json and
part_v.json beside (the lock's sha256, the settings, the saved runs with their run.json's sha256, the files of record
with theirs and the errors of record the flags are read from, the two flags of record, each part's identity, part V's
sets dropped by E199's reader, each (setting, panel, condition)'s `is_worse` and `G.compare` on T and on the eight
wirings, the commits). Nothing else is written; a part that stops writes its json only.

Memory: part A holds one saved run at a time; part V the family's eight validation2 runs and one setting's eight (E175's
loader reads every saved window), a few GB at most.

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no
class of record changes; only Pratyush's hemibrain (the family's eight wirings); only Yang's processed products.

Concentrations: part A scores the APL16 somata without paa, euc and -aPine, whose model input is the ORN data within 1
log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE); they still enter through the curve of record, set on all
16 (CURVE_NOTE), and the APL16 numbers of record involve them. Validation2's odors are at the lab's concentrations.

Usage (from the repository root, with -m; once E203's lock is committed and final):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_other_panels --part a
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_other_panels --part v
    ./venv/bin/python -u -m experiments.E203_other_panels --part list      # the saved runs' folders; no error read
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib
import json
import os
import socket
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E203_guard_readings as G
from kcq import harness as H

SCRIPT = 'experiments/E203_other_panels.py'
PART_A, PART_V = 'A', 'V'
PART_FILES: Dict[str, str] = {PART_A: 'part_a.csv', PART_V: 'part_v.csv'}
PROVENANCE_FILES: Dict[str, str] = {PART_A: 'part_a.json', PART_V: 'part_v.json'}
COLUMNS: Tuple[str, ...] = G.OTHER_PANEL_COLUMNS
# test hooks: {'results_<experiment>': ...} replace another experiment's results folder (the score_panels.csv of record)
DIRS: Dict[str, Path] = {}

SOMA = 'kc_soma'
APL16 = 'apl16'
APL16_CONDITIONS: Tuple[str, ...] = ('on', 'off')
V2 = 'validation2'
V2_CONDITION = 'on'
V2_SETS: Tuple[str, ...] = ('i', 'j')
# the panel column of part V's rows: each set its own panel, so that a row is one (setting, panel, condition, wiring)
V2_PANELS: Dict[str, str] = {s: f'{V2}_set_{s}' for s in V2_SETS}
ODOR_SEP = '|'
MATCHED = 'matched'            # part A's reading: the 13 odors at matched concentrations
OF_RECORD = 'record'           # the 16 odors of record (the identity against E181's and E198's score_panels.csv)
RECORD_TOL = G.IDENTITY_TOL    # 0.0005: the errors of record returned on every wiring (step I's tolerance)
# the keys of record (E136's '<input>/<panel>/<condition>'), per part and (panel, condition) of its rows
RECORD_KEYS: Dict[str, Tuple[str, str, str]] = {'apl16/on': (APL16, APL16, 'on'), 'apl16/off': (APL16, APL16, 'off'),
                                                V2: (V2, V2, V2_CONDITION)}
RECORD_FILES: Tuple[Tuple[str, str], ...] = (('E181_bound_and_depletion_terms', 'score_panels.csv'),
                                             ('E198_pulse_bar_panels', 'score_panels.csv'))
RECORD_VIEWS = 'strength'      # score_panels' 'views' on the measure in force (E139's strength by odor)
FAMILY_TOL = 1e-9              # part V: the family's errors by E199's reader the same beside every setting
# part A's json, beside H.APPROX_CONC_NOTE (the rulings, notes/E203_rulings.md section 2, D1 and D8)
CURVE_NOTE = ('Part A scores the APL16 somata on the 13; the curve of record is set on all 16, so paa, euc and '
              '-aPine still enter through the curve.')

# the saved runs: per setting (and the family), its name registered with E136's score functions, its arm in the runs'
# tags, and the experiments whose read folders hold its runs, in the order searched
Source = namedtuple('Source', 'registered arm experiments')
FAMILY = 'family@flies'
ACCOM_ARM = f'{G.CELL}-a500t'
SOURCES: Dict[str, Source] = {
    FAMILY: Source('E175:family@record', 'family', ('E175_flies_pulse_stages',)),
    f'{G.CELL}@flies': Source(f'E178:{G.CELL}@record', G.CELL, ('E178_additive_term_pulses',)),
    f'{G.CELL}-dep0.01@flies': Source(f'E181:{G.CELL}-dep0.01@record', f'{G.CELL}-dep0.01',
                                      ('E181_bound_and_depletion_terms',)),
    f'{G.CELL}-dep0.03@flies': Source(f'E181:{G.CELL}-dep0.03@record', f'{G.CELL}-dep0.03',
                                      ('E181_bound_and_depletion_terms',)),
    f'{G.CELL}-a500t@flies': Source(f'E198:{ACCOM_ARM}@record', ACCOM_ARM,
                                    ('E198_pulse_bar_panels', 'E181_bound_and_depletion_terms')),
}
PANELS_READ: Tuple[str, ...] = (APL16, V2)


# ---------------------------------------------------------------------------
# small helpers

def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _commits() -> dict:
    return H.code_commits()


def _js(o):
    """A JSON-able copy (numpy scalars and arrays, tuples, paths; NaN and infinities as None)."""
    if isinstance(o, Mapping):
        return {str(k): _js(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [_js(v) for v in o]
    if isinstance(o, np.ndarray):
        return [_js(v) for v in o.tolist()]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (float, np.floating)):
        f = float(o)
        return f if np.isfinite(f) else None
    if isinstance(o, Path):
        return str(o)
    return o


def _write_json(name: str, obj) -> Path:
    """A record to results/E203_guard_readings/<name> (`G.results_dir`), written atomically."""
    path = Path(G.results_dir()) / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_js(obj), indent=1) + '\n')
    os.replace(tmp, path)
    return path


def _sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _lock_sha(lock: Mapping) -> Optional[str]:
    v = lock.get('sha256') if isinstance(lock, Mapping) else None
    return str(v) if v else None


def _canon(o) -> str:
    return json.dumps(_js(o), sort_keys=True)


# ---------------------------------------------------------------------------
# the lock and the settings

def check_lock(lock: Optional[Mapping]) -> dict:
    """The committed final lock (`G.require_lock(final=True)`: a draft lock is refused, since its open points wait on a
    planning ruling; viki's post of 2026-12-21 21:47), refusing (PermissionError) a `lock` that is not it; whatever
    `require_lock` raises is raised."""
    committed = G.require_lock(final=True)
    if not isinstance(committed, Mapping) or not committed:
        raise PermissionError("E203's require_lock returned no lock: parts A and V read nothing before it is committed")
    if lock is None:
        return dict(committed)
    if not isinstance(lock, Mapping):
        raise PermissionError(f'the lock given is a {type(lock).__name__}, not a lock')
    a, b = _lock_sha(lock), _lock_sha(committed)
    same = (a == b) if (a or b) else (_canon(lock) == _canon(committed))
    if not same:
        raise PermissionError(f"the lock given (sha256 {a}) is not E203's committed lock (sha256 {b})")
    return dict(committed)


def lock_names_3141(lock: Mapping) -> List[str]:
    """The settings at 3141 the lock names (its 'settings_at_3141', else those of its 'settings' among SETTINGS_3141);
    ValueError if it names none of them."""
    named = lock.get('settings_at_3141')
    if named is None:
        named = [n for n in (lock.get('settings') or []) if n in G.SETTINGS_3141]
    if not named:
        raise ValueError('the lock names none of the settings at 3141')
    return [str(n) for n in named]


def lock_detail(lock: Mapping, name: str) -> dict:
    """A setting's row of the lock's 'settings_detail' ({} if none)."""
    return dict({r.get('name'): r for r in (lock.get('settings_detail') or [])}.get(name) or {})


def settings_read(lock: Mapping, log=print) -> List['G.Setting']:
    """The settings at 3141 that the lock names (`lock_names_3141`), as `G.settings_at_3141` gives them, each one of
    SOURCES at the flies' pulses; those of SETTINGS_3141 the lock does not name are logged and not read (a part reads
    only what the lock names). ValueError, stopping the part, if none is left, one is not in SOURCES or listed twice,
    one is not at the flies' pulses, or its arm (the lock's settings_detail, and the Setting's) is not its saved
    runs' arm (the rulings, D4)."""
    named = lock_names_3141(lock)
    bad = [n for n in named if n not in SOURCES or n == FAMILY]
    if bad:
        raise ValueError(f'settings at 3141 with no saved runs named here (SOURCES): {bad}')
    if len(set(named)) < len(named):
        raise ValueError(f'a setting at 3141 named twice: {named}')
    got = [s for s in G.settings_at_3141(lock) if str(s.name) in set(named)]
    missing = [n for n in named if n not in [str(s.name) for s in got]]
    if missing:
        raise ValueError(f'settings_at_3141 does not give {missing}, which the lock names')
    lacking = [n for n in G.SETTINGS_3141 if n not in named]
    if lacking:
        log(f'E203 parts A and V: the lock does not name {lacking}; they are not read')
    for s in got:
        det = lock_detail(lock, s.name)
        pulses = {str(s.pulse)} | ({str(det['pulse'])} if det.get('pulse') else set())
        if pulses != {G.FLIES}:
            raise ValueError(f"{s.name}: pulse {sorted(pulses)}, not the flies' pulses ({G.FLIES!r})")
        arms = {str(s.arm)} | ({str(det['arm'])} if det.get('arm') else set())
        if arms != {SOURCES[s.name].arm}:
            raise ValueError(f"{s.name}: the lock's arm {sorted(arms)} is not its saved runs' arm "
                             f"{SOURCES[s.name].arm!r} ({SOURCES[s.name].registered}); a part reads only what the "
                             f"lock names")
    return got


# ---------------------------------------------------------------------------
# the saved runs (no error read)

def read_dirs(experiments: Sequence[str]) -> List[Path]:
    """The read folders of the experiments, in order, as each one's `read_dirs` gives them: its outputs/<experiment>/
    read/ (this checkout's), then the model-output archive's data/model_outputs/<experiment>/read/."""
    out: List[Path] = []
    for e in experiments:
        out.extend(Path(d) for d in importlib.import_module(f'experiments.{e}').read_dirs())
    return out


def run_tag(arm: str, panel: str, wiring: str) -> str:
    """E175's tag of a saved read, '<arm>_<panel>_<wiring>' (its `read_tag`)."""
    from experiments import E175_flies_pulse_stages as P
    return P.read_tag(P.ReadPt(arm, panel, wiring))


INVENTORY_COLUMNS: Tuple[str, ...] = ('name', 'registered', 'panel', 'wiring', 'tag', 'folder')


def run_inventory(names: Optional[Sequence[str]] = None, panels: Sequence[str] = PANELS_READ,
                  wirings: Sequence[str] = G.ALL_WIRINGS, digests: bool = False) -> pd.DataFrame:
    """Per name (default the family and the four settings), panel and wiring, the saved run's tag and the folder that
    holds it ('' if none), as the registered loaders find them (the first of `read_dirs` with '<tag>_run.json'), with
    `digests` the sha256 of its run.json ('run_json_sha256'). No run is loaded and no error read."""
    names = list(SOURCES) if names is None else list(names)
    rows = []
    for n in names:
        src = SOURCES[n]
        dirs = read_dirs(src.experiments)
        for p in panels:
            for w in wirings:
                tag = run_tag(src.arm, p, w)
                d = next((Path(x) for x in dirs if (Path(x) / f'{tag}_run.json').exists()), None)
                row = dict(name=n, registered=src.registered, panel=p, wiring=w, tag=tag, folder=str(d) if d else '')
                if digests:
                    row['run_json_sha256'] = _sha256_file(d / f'{tag}_run.json') if d else ''
                rows.append(row)
    cols = list(INVENTORY_COLUMNS) + (['run_json_sha256'] if digests else [])
    return pd.DataFrame(rows, columns=cols)


def require_runs(inv: pd.DataFrame) -> None:
    """FileNotFoundError naming every run the inventory did not find."""
    miss = inv[inv['folder'].astype(str) == '']
    if len(miss):
        raise FileNotFoundError('saved runs not found: ' + ', '.join(f'{r.name} {r.panel} {r.wiring}'
                                                                     for r in miss.itertuples()))


# ---------------------------------------------------------------------------
# the errors of record (E181's and E198's score_panels.csv)

def _results(experiment: str) -> Path:
    """Another experiment's results folder (DIRS 'results_<experiment>' in tests)."""
    k = f'results_{experiment}'
    return Path(DIRS[k]) if k in DIRS else H.shared_dir() / 'results' / experiment


def record_files() -> List[Path]:
    return [_results(e) / f for e, f in RECORD_FILES]


def record_table() -> pd.DataFrame:
    """E181's and E198's score_panels.csv rows on the measure (views RECORD_VIEWS) at the flies' pulses, on the eight
    wirings, with their file ('source')."""
    parts = []
    for path in record_files():
        t = pd.read_csv(path)
        t = t[t['views'].astype(str) == RECORD_VIEWS]
        if 'pulse' in t:
            t = t[t['pulse'].isna() | (t['pulse'].astype(str) == G.FLIES)]
        t = t[t['wiring'].astype(str).isin(G.ALL_WIRINGS)]
        parts.append(t.assign(source=str(path)))
    return pd.concat(parts, ignore_index=True, sort=False)


def record_errors(table: pd.DataFrame, registered: str, key: Tuple[str, str, str]) -> Dict[str, float]:
    """A registered name's errors of record per wiring on one (input, panel, condition) (pure; {} if none);
    ValueError where two rows of record differ on one wiring."""
    x = table[(table['arm'].astype(str) == registered) & (table['input'].astype(str) == key[0])
              & (table['panel'].astype(str) == key[1]) & (table['condition'].astype(str) == key[2])]
    out: Dict[str, float] = {}
    for r in x.itertuples():
        w, e = str(r.wiring), float(r.error)
        if w in out and out[w] != e:
            raise ValueError(f'{registered} {"/".join(key)} {w}: two errors of record ({out[w]}, {e})')
        out[w] = e
    return out


def worse_of_record(arm: Mapping[str, float], family: Mapping[str, float]) -> bool:
    """`G.is_worse` of a setting's errors of record against the family's, with the family's spread of record
    (`G.spread_of` over its eight wirings); ValueError when a wiring is missing."""
    miss = [w for w in G.ALL_WIRINGS if w not in arm or w not in family]
    if miss:
        raise ValueError(f'errors of record missing on {miss}')
    return bool(G.is_worse(arm, family, G.spread_of(family, G.ALL_WIRINGS)))


def worse_of_record_t(arm: Mapping[str, float], family: Mapping[str, float]) -> bool:
    """The record's own flag (the rulings, D2): worse than the family's beyond the spread on T only, as E181's and
    E198's classes read a held-out panel (E136's `compare` on T, its 'worse_than_spread'), with the family's spread of
    record over its eight wirings; ValueError when a wiring is missing."""
    from experiments import E136_stage_population_fit as E136
    miss = [w for w in G.ALL_WIRINGS if w not in arm or w not in family]
    if miss:
        raise ValueError(f'errors of record missing on {miss}')
    c = E136.compare(arm, family, G.spread_of(family, G.ALL_WIRINGS), list(G.T_WIRINGS))
    return bool(c['worse_than_spread'])


def record_flags(of_rec: Mapping[str, Mapping[str, float]], pairs: Sequence[Tuple[str, str, str]]) -> List[dict]:
    """Per (setting, record key, the family's key in `of_rec`) the two flags of record (pure): 'of_record_worse' (the
    same rule as the parts', T and the eight wirings) and 'of_record_worse_t' (the record's own, T only), and whether
    they differ."""
    out = []
    for setting, key, fam in pairs:
        try:
            a, t = worse_of_record(of_rec[key], of_rec[fam]), worse_of_record_t(of_rec[key], of_rec[fam])
        except (KeyError, ValueError):      # a record not complete: the identity stops the part
            a = t = None
        out.append(dict(setting=setting, record=key, of_record_worse=a, of_record_worse_t=t,
                        differ=None if a is None else bool(a != t)))
    return out


# ---------------------------------------------------------------------------
# reading E136's way, with E181's and E198's registrations

@contextlib.contextmanager
def registered(F) -> Iterator[object]:
    """E136's score functions `F` with the family, the cell and its three arms registered as E181's and E198's scores
    register them (E181's `register_references` and `register`, E198's `load_arm_run`); the loaders restored after."""
    from experiments import E181_bound_and_depletion_terms as E181
    from experiments import E198_pulse_bar_panels as E198
    before = dict(F.VARIANT_LOADERS)
    try:
        E181.register_references(F)
        E181.register(F, [SOURCES[f'{G.CELL}-dep0.01@flies'].arm, SOURCES[f'{G.CELL}-dep0.03@flies'].arm])
        F.register_variant(E198.arm_variant_name(ACCOM_ARM), E198.load_arm_run)
        miss = [s.registered for s in SOURCES.values() if s.registered not in F.VARIANT_LOADERS]
        if miss:
            raise RuntimeError(f"not registered by E181's and E198's registrations: {miss}")
        yield F
    finally:
        F.VARIANT_LOADERS.clear()
        F.VARIANT_LOADERS.update(before)


@contextlib.contextmanager
def e136_registered() -> Iterator[object]:
    """E136's score functions with the measure of record (E175's `e136`: E139's strength by odor), its gate checked
    (`require_gate`, as E181's and E198's scores check it) and the names registered (`registered`)."""
    from experiments import E175_flies_pulse_stages as P
    with P.e136() as F:
        F.require_gate()
        with registered(F):
            yield F


# ---------------------------------------------------------------------------
# part A: the APL16 somata on the matched odors

def matched_odors(model_odors: Sequence[str], fly_odors: Sequence[str]) -> List[str]:
    """The odors part A reads (pure): the model's, in its order, that the flies have and that are APL16_MATCHED_ODORS;
    ValueError unless they are all 13."""
    have, want = set(fly_odors), set(G.APL16_MATCHED_ODORS)
    od = [o for o in model_odors if o in have and o in want]
    if sorted(od) != sorted(want):
        raise ValueError(f'the matched odors read are {od}, not the 13 of {list(G.APL16_MATCHED_ODORS)}')
    return od


def panel_errors(pops: Mapping[str, object], fly_pops: Sequence[object], odors: Sequence[str], edges,
                 parts: Optional[Sequence[str]]) -> Dict[str, float]:
    """Per wiring (the keys of `pops`, the model's populations) its population error against the flies on `odors`
    (pure): kcq.population_fit's `fly_reference(fly_pops, odors, edges, parts)` and `wirings_as_flies`, as E136's
    `score_panels` reads a held-out panel."""
    from kcq import population_fit as PF
    ws = list(pops)
    ref = PF.fly_reference(list(fly_pops), list(odors), edges, parts=parts)
    tab = PF.wirings_as_flies([pops[w] for w in ws], ref)
    return {w: float(tab['error'].iloc[i]) for i, w in enumerate(ws)}


def read_somata(F, run, panel: str, wiring: str, cache, lock134: Mapping,
                conditions: Sequence[str]) -> Dict[str, object]:
    """Per condition, one saved run's KC somata on a panel as E136's `score_panels` reads them (kcq.stage_readings'
    `read_run` with E134's lock, `cache` and E136's seed index of the wiring)."""
    from kcq import stage_readings as R
    rd = R.read_run(run, stages=[SOMA], lock=lock134, flies=cache, seed_index=F.seed_index(wiring))
    out = {}
    for c in conditions:
        pop = rd.populations.get((SOMA, panel, c))
        if pop is None:
            raise RuntimeError(f'{getattr(run, "tag", run)} {wiring}: no KC somata read on {panel} with APL {c} '
                               f'({rd.skipped})')
        out[c] = pop
    return out


def apl16_populations(F, registered: str, cache, lock134: Mapping, wirings: Sequence[str] = G.ALL_WIRINGS
                      ) -> Dict[str, Dict[str, object]]:
    """Per condition ('on', 'off') and wiring, a registered name's APL16 KC somata as E136's `score_panels` reads them
    (`F.load_read`, `read_somata`), one run in memory at a time; FileNotFoundError naming a missing run."""
    out: Dict[str, Dict[str, object]] = {c: {} for c in APL16_CONDITIONS}
    for w in wirings:
        run = F.load_read(F.ReadPoint(registered, APL16, w, None))
        if run is None:
            raise FileNotFoundError(f'{registered}: no saved APL16 run on {w}')
        for c, pop in read_somata(F, run, APL16, w, cache, lock134, APL16_CONDITIONS).items():
            out[c][w] = pop
        del run
    return out


def apl16_flies(cache, condition: str) -> Tuple[List[object], List[str]]:
    """The APL16 flies of one condition and their odors, as E136's `score_panels` reads them (E134's
    `fly_side_read`)."""
    from experiments import E134_population_baseline as B
    fl = cache.get((SOMA, APL16, condition))
    if fl is None:
        raise RuntimeError(f'no recorded KC somata on the APL16 panel with APL {condition}')
    fp, have = B.fly_side_read(fl)
    return list(fp), list(have)


def breadth_edges(n_odors: int):
    """E134's breadth bins for a panel read on `n_odors` odors (as E136's `score_panels` gives them)."""
    from experiments import E134_population_baseline as B
    return B.breadth_edges(n_odors)


def apl16_errors(F, registered: str, cache, lock134: Mapping, parts: Optional[Sequence[str]],
                 wirings: Sequence[str] = G.ALL_WIRINGS) -> Dict[Tuple[str, str], dict]:
    """Per (condition, reading) a registered name's APL16 errors per wiring ('errors') and the odors read ('odors'):
    the 16 odors of record (OF_RECORD; E136's `score_panels`' odors: the model's that the flies have) and the 13
    matched odors (MATCHED), from the same reads."""
    pops = apl16_populations(F, registered, cache, lock134, wirings)
    out: Dict[Tuple[str, str], dict] = {}
    for c in APL16_CONDITIONS:
        fp, have = apl16_flies(cache, c)
        cols = list(pops[c][wirings[0]].values.columns)
        od16 = [o for o in cols if o in set(have)]
        od13 = matched_odors(cols, have)
        for reading, od in ((OF_RECORD, od16), (MATCHED, od13)):
            out[(c, reading)] = dict(errors=panel_errors(pops[c], fp, od, breadth_edges(len(od)), parts),
                                     odors=list(od))
    return out


def record_check(mine: Mapping[str, Mapping[str, float]], record: Mapping[str, Mapping[str, float]],
                 tol: float = RECORD_TOL) -> dict:
    """The errors on the 16 odors of record against E181's and E198's (pure): per '<name> <condition>' the largest
    absolute difference over the eight wirings; 'ok' False where one is beyond `tol` or a wiring is missing."""
    per = {}
    for k, m in mine.items():
        r = record.get(k) or {}
        miss = [w for w in G.ALL_WIRINGS if w not in m or w not in r]
        d = [abs(float(m[w]) - float(r[w])) for w in G.ALL_WIRINGS if w in m and w in r]
        mx = float(max(d)) if d else float('nan')
        per[k] = dict(max_abs_diff=mx, missing=miss, ok=bool(not miss and mx <= tol))
    return dict(tol=float(tol), per=per, ok=bool(per) and all(v['ok'] for v in per.values()))


def part_a(lock: Optional[Mapping], log=print) -> pd.DataFrame:
    """Part A (refuses unless `check_lock` passes): the four settings at 3141 and the family on the APL16 input, the
    KC somata on the 13 matched odors with APL on and off, after the identity on the 16 odors of record (RuntimeError
    if it fails: an error of the path, nothing written but part_a.json); part_a.csv (OTHER_PANEL_COLUMNS) and
    part_a.json (provenance)."""
    t0 = time.time()
    lock = check_lock(lock)
    settings = settings_read(lock, log)
    names = [FAMILY] + [s.name for s in settings]
    inv = run_inventory(names, (APL16,), digests=True)
    require_runs(inv)
    rec = record_table()
    from kcq import stage_readings as R
    errs: Dict[str, Dict[Tuple[str, str], dict]] = {}
    with e136_registered() as F:
        parts = F.measure_parts(F.MEASURES[F.MEASURE])
        measure = dict(name=F.MEASURE, views=F.MEASURES[F.MEASURE], parts=parts)
        lock134 = R.require_lock()
        cache = R.FlyCache()
        for n in names:
            errs[n] = apl16_errors(F, SOURCES[n].registered, cache, lock134, parts)
            log(f'E203 part A: {n} ({SOURCES[n].registered}) read on the APL16 input ({time.time() - t0:.0f} s)')
    keys = [(n, c) for n in names for c in APL16_CONDITIONS]
    mine = {f'{n} {c}': errs[n][(c, OF_RECORD)]['errors'] for n, c in keys}
    of_rec = {f'{n} {c}': record_errors(rec, SOURCES[n].registered, RECORD_KEYS[f'{APL16}/{c}']) for n, c in keys}
    check = record_check(mine, of_rec)
    flags = record_flags(of_rec, [(s.name, f'{s.name} {c}', f'{FAMILY} {c}') for s in settings
                                  for c in APL16_CONDITIONS])
    flag_of = {f['record']: f for f in flags}
    prov = provenance(PART_A, lock, settings, names, inv, t0, measure=measure, record_check=check, record=of_rec,
                      record_keys={c: '/'.join(RECORD_KEYS[f'{APL16}/{c}']) for c in APL16_CONDITIONS},
                      record_flags=flags, record_flags_differ=[f for f in flags if f['differ']],
                      odors={f'{c} {rd}': errs[FAMILY][(c, rd)]['odors'] for c in APL16_CONDITIONS
                             for rd in (OF_RECORD, MATCHED)},
                      concentrations=H.APPROX_CONC_NOTE, curve_note=CURVE_NOTE)
    if not check['ok']:
        bad = {k: v for k, v in check['per'].items() if not v['ok']}
        _write_json(PROVENANCE_FILES[PART_A], dict(prov, stopped=True, why='the identity on the 16 odors of record'))
        raise RuntimeError(f"part A: the reads on the 16 odors of record do not return E181's and E198's errors within "
                           f'{RECORD_TOL}: {bad}')
    rows = []
    for s in settings:
        for c in APL16_CONDITIONS:
            m, fam = errs[s.name][(c, MATCHED)], errs[FAMILY][(c, MATCHED)]
            if m['odors'] != fam['odors']:
                raise RuntimeError(f"part A: {s.name} {c}: odors {m['odors']} against the family's {fam['odors']}")
            worse = flag_of[f'{s.name} {c}']['of_record_worse']
            rows += panel_rows(PART_A, s, APL16, c, m['odors'], m['errors'], fam['errors'], worse)
    df = pd.DataFrame(rows, columns=list(COLUMNS))
    G.write_csv(df, PART_FILES[PART_A])
    t_flags = {(f['setting'], APL16, f['record'].rsplit(' ', 1)[1]): f['of_record_worse_t'] for f in flags}
    _write_json(PROVENANCE_FILES[PART_A], dict(prov, stopped=False, groups=group_summary(df, t_flags),
                                               seconds=round(time.time() - t0, 1)))
    log(f'E203 part A: {len(df)} rows to {PART_FILES[PART_A]}; the two flags of record differ for '
        f"{[f['record'] for f in flags if f['differ']]} ({time.time() - t0:.0f} s)")
    return df


# ---------------------------------------------------------------------------
# part V: validation2's sets i and j

def set_reading(runs: Mapping[str, object], family_runs: Mapping[str, object], set_name: str,
                wirings: Sequence[str] = G.ALL_WIRINGS) -> dict:
    """E199's reader of set i or j, unchanged (`E199.set_reading`): per wiring the setting's ('arm') and the family's
    ('base') strength errors against the set's flies on its own odors, or {'dropped': why}."""
    from experiments import E199_spike_drive_refit as E199
    return E199.set_reading(runs, family_runs, set_name, wirings)


def set_odors(set_name: str) -> List[str]:
    """A set's own odors in validation2's order (E151's `reading_odors`, the odors of its `set_reference`)."""
    from experiments import E151_validation2_other_flies as E151
    return list(E151.reading_odors(set_name))


def v2_runs(F, registered: str, wirings: Sequence[str] = G.ALL_WIRINGS) -> Dict[str, object]:
    """A registered name's validation2 runs per wiring (`F.load_read`); FileNotFoundError naming a missing run."""
    runs = {w: F.load_read(F.ReadPoint(registered, V2, w, None)) for w in wirings}
    miss = [w for w, r in runs.items() if r is None]
    if miss:
        raise FileNotFoundError(f'{registered}: no saved validation2 run on {miss}')
    return runs


def v2_record_errors(F, runs: Mapping[str, object], cache, lock134: Mapping, parts: Optional[Sequence[str]]
                     ) -> Dict[str, float]:
    """Per wiring, validation2's KC somata of saved runs under the reading of record, as E136's `score_panels` reads
    the panel (`read_somata` with the flies' FlyCache of record; E134's `fly_side_read`: the largest odor set that at
    least 6 flies share, and those flies; the model's odors the flies have; `panel_errors` on the measure in force):
    the identity of part V against E181's and E198's score_panels.csv (the rulings, section 2)."""
    from experiments import E134_population_baseline as B
    pops = {w: read_somata(F, r, V2, w, cache, lock134, (V2_CONDITION,))[V2_CONDITION] for w, r in runs.items()}
    fl = cache.get((SOMA, V2, V2_CONDITION))
    if fl is None:
        raise RuntimeError('no recorded KC somata on validation2')
    fp, have = B.fly_side_read(fl)
    od = [o for o in pops[next(iter(pops))].values.columns if o in set(have)]
    return panel_errors(pops, fp, od, breadth_edges(len(od)), parts)


def part_v(lock: Optional[Mapping], log=print) -> pd.DataFrame:
    """Part V (refuses unless `check_lock` passes): the four settings at 3141 against the family on validation2's sets
    i and j, each on its own odors by E199's reader; part_v.csv (OTHER_PANEL_COLUMNS) and part_v.json (provenance:
    the identity, the two flags of record, the sets E199's reader dropped, with why). It stops (RuntimeError, writing
    part_v.json only) where the runs read as of record on validation2 (`v2_record_errors`) do not return E181's and
    E198's errors within RECORD_TOL on every wiring (checked for the family, then for each setting before its sets
    are read), or where the family's errors by E199's reader differ beside the settings beyond FAMILY_TOL."""
    from kcq import stage_readings as R
    t0 = time.time()
    lock = check_lock(lock)
    settings = settings_read(lock, log)
    names = [FAMILY] + [s.name for s in settings]
    inv = run_inventory(names, (V2,), digests=True)
    require_runs(inv)
    rec = record_table()
    of_rec = {f'{n} {V2}': record_errors(rec, SOURCES[n].registered, RECORD_KEYS[V2]) for n in names}
    flags = record_flags(of_rec, [(s.name, f'{s.name} {V2}', f'{FAMILY} {V2}') for s in settings])
    flag_of = {f['setting']: f for f in flags}
    common = dict(record_key='/'.join(RECORD_KEYS[V2]), record=of_rec, record_flags=flags,
                  record_flags_differ=[f for f in flags if f['differ']], odors={k: set_odors(k) for k in V2_SETS},
                  reader="E199's set_reading (E151's read_population with the set's flies, set_reference of the set on "
                         "its own odors, the strength view's error)")
    rows, drops, fam_seen, mine = [], [], {}, {}
    check: dict = {}

    def checked(name: str) -> None:
        nonlocal check
        check = record_check(mine, {k: of_rec[k] for k in mine})
        if not check['ok']:
            bad = {k: v for k, v in check['per'].items() if not v['ok']}
            _write_json(PROVENANCE_FILES[PART_V], dict(
                provenance(PART_V, lock, settings, names, inv, t0, record_check=check, drops=drops, **common),
                stopped=True, why=f'the identity on validation2 of record ({name})'))
            raise RuntimeError(f"part V: the runs read as of record on validation2 do not return E181's and E198's "
                               f'errors within {RECORD_TOL}: {bad}')

    with e136_registered() as F:
        parts = F.measure_parts(F.MEASURES[F.MEASURE])
        measure = dict(name=F.MEASURE, views=F.MEASURES[F.MEASURE], parts=parts)
        lock134 = R.require_lock()
        cache = R.FlyCache()
        fam_runs = v2_runs(F, SOURCES[FAMILY].registered)
        mine[f'{FAMILY} {V2}'] = v2_record_errors(F, fam_runs, cache, lock134, parts)
        checked(FAMILY)
        for s in settings:
            runs = v2_runs(F, SOURCES[s.name].registered)
            mine[f'{s.name} {V2}'] = v2_record_errors(F, runs, cache, lock134, parts)
            checked(s.name)
            worse = flag_of[s.name]['of_record_worse']
            for set_name in V2_SETS:
                r = set_reading(runs, fam_runs, set_name, G.ALL_WIRINGS)
                if 'dropped' in r:
                    drops.append(dict(setting=s.name, set=set_name, why=r['dropped']))
                    log(f"E203 part V: {s.name} set {set_name} dropped by E199's reader: {r['dropped']}")
                    continue
                fam_seen.setdefault(set_name, []).append(dict(r['base']))
                rows += panel_rows(PART_V, s, V2_PANELS[set_name], V2_CONDITION, set_odors(set_name), r['arm'],
                                   r['base'], worse)
            del runs
            log(f'E203 part V: {s.name} read as of record and on sets {list(V2_SETS)} ({time.time() - t0:.0f} s)')
    fam_diff = {k: float(max((abs(float(v[w]) - float(vs[0][w])) for v in vs for w in vs[0]), default=0.0))
                for k, vs in fam_seen.items()}
    prov = provenance(PART_V, lock, settings, names, inv, t0, measure=measure, record_check=check, drops=drops,
                      family_max_abs_diff=fam_diff, **common)
    if any(v > FAMILY_TOL for v in fam_diff.values()):
        _write_json(PROVENANCE_FILES[PART_V], dict(prov, stopped=True, why="the family's errors differ by setting"))
        raise RuntimeError(f"part V: the family's errors differ beside the settings: {fam_diff}")
    df = pd.DataFrame(rows, columns=list(COLUMNS))
    G.write_csv(df, PART_FILES[PART_V])
    t_flags = {(f['setting'], V2_PANELS[k], V2_CONDITION): f['of_record_worse_t'] for f in flags for k in V2_SETS}
    _write_json(PROVENANCE_FILES[PART_V], dict(prov, stopped=False, groups=group_summary(df, t_flags),
                                               seconds=round(time.time() - t0, 1)))
    log(f'E203 part V: {len(df)} rows to {PART_FILES[PART_V]}, {len(drops)} set(s) dropped; the two flags of record '
        f"differ for {[f['setting'] for f in flags if f['differ']]} ({time.time() - t0:.0f} s)")
    return df


# ---------------------------------------------------------------------------
# the rows and the records

def panel_rows(part: str, setting: 'G.Setting', panel: str, condition: str, odors: Sequence[str],
               errors: Mapping[str, float], family: Mapping[str, float], of_record_worse: bool,
               wirings: Sequence[str] = G.ALL_WIRINGS) -> List[dict]:
    """One row per wiring (pure; OTHER_PANEL_COLUMNS): the error, the family's, the change (the setting's less the
    family's), the spread (`G.spread_of` of the family's errors over the eight wirings) and `of_record_worse`;
    ValueError when a wiring is missing."""
    miss = [w for w in wirings if w not in errors or w not in family]
    if miss:
        raise ValueError(f'{setting.name} {panel} {condition}: errors missing on {miss}')
    spread = float(G.spread_of(family, wirings))
    return [dict(part=part, setting=str(setting.name), pulse=str(setting.pulse), panel=panel, condition=condition,
                 odors=ODOR_SEP.join(odors), wiring=w, error=float(errors[w]), family_error=float(family[w]),
                 change=float(errors[w]) - float(family[w]), spread=spread, of_record_worse=bool(of_record_worse))
            for w in wirings]


def group_summary(df: pd.DataFrame, t_flags: Optional[Mapping[Tuple[str, str, str], bool]] = None) -> List[dict]:
    """Per (setting, panel, condition) of a part's rows: worse of record by the parts' rule ('of_record_worse') and
    the record's own T-only flag beside it ('of_record_worse_t', from `t_flags`; the rulings, D2), `G.is_worse` under
    the part's reading, and `G.compare` on T and on the eight wirings (a description for the note; the score reads the
    rows)."""
    out = []
    for (s, p, c), g in df.groupby(['setting', 'panel', 'condition'], sort=False):
        e = {str(r.wiring): float(r.error) for r in g.itertuples()}
        f = {str(r.wiring): float(r.family_error) for r in g.itertuples()}
        sp = float(g['spread'].iloc[0])
        a = bool(g['of_record_worse'].iloc[0])
        t = (t_flags or {}).get((s, p, c))
        out.append(dict(setting=s, panel=p, condition=c, of_record_worse=a, of_record_worse_t=t,
                        flags_differ=None if t is None else bool(a != t), worse=bool(G.is_worse(e, f, sp)),
                        spread=sp, compare_T=G.compare(e, f, G.T_WIRINGS), compare_8=G.compare(e, f, G.ALL_WIRINGS)))
    return out


def provenance(part: str, lock: Mapping, settings: Sequence['G.Setting'], names: Sequence[str], inv: pd.DataFrame,
               t0: float, **extra) -> dict:
    """A part's record: the lock's sha256, the settings as the lock holds them, the sources and their saved runs (with
    their run.json's sha256), the files of record (with theirs), the commits, the host and time, and `extra`."""
    return dict(experiment=G.EXPERIMENT, script=SCRIPT, part=part, entry=G.ENTRY, lock_sha256=_lock_sha(lock),
                settings=[dict(name=s.name, pulse=s.pulse, source=s.source, arm=s.arm, loader=s.loader, role=s.role)
                          for s in settings],
                sources={n: SOURCES[n]._asdict() for n in names}, runs=inv.to_dict('records'),
                record_files=[dict(path=str(p), sha256=_sha256_file(p)) for p in record_files()],
                columns=list(COLUMNS), host=_host(), time=_now(), seconds=round(time.time() - t0, 1),
                **_commits(), **extra)


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=['a', 'v', 'list'])
    args = ap.parse_args(argv)
    if args.part == 'list':
        inv = run_inventory()
        with pd.option_context('display.width', 250, 'display.max_rows', 500, 'display.max_colwidth', 120):
            print(inv.to_string(index=False))
        print(f"{int((inv['folder'] != '').sum())} of {len(inv)} saved runs found; no run loaded and no error read")
        return
    lock = G.require_lock(final=True)
    if args.part == 'a':
        part_a(lock)
    else:
        part_v(lock)


if __name__ == '__main__':
    main()

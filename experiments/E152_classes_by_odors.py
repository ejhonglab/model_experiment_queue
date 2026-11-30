#!/usr/bin/env python3
"""E152's part B, the classes since the stage fit by odors: the strength parts of every class of E136, E139, E141, E145
and E149 recomputed on parts of each panel's odors (hal's part of the stage errors through the odors' sampling;
experiment_priorities.md, E152, design step 6; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-11-29 10:51; hal's part claimed 2026-11-29 11:11). The lock, the readings, the draws and a part's view are disco's
(experiments/E152_odor_sampling.py); disco's `--part score` calls `score_part_b(lock)`. No simulation and no fit.

What is recomputed (E143's recomputation of the classes, given a part of each panel's odors in place of a resample of
the flies): every class record is read again by E136's `classify` ladder on its comparisons made on the part (E136's
`compare`, the bar IMPROVE_SE standard errors), with every value, spread and bar taken on the part:
- megamat: the class's arm and the unrefitted family on the arm's read wirings, each stage's strength error against
  the class's read half of the flies by that half's own reading (disco's `rows_errors`, 'sub:<indices>' of E136's
  split), the megamat stage error the root mean square of the four stages; the spreads the SD over the family's eight
  wirings against E136's held-out half on the same part (the spreads every class table took, E145's and E149's
  included); megamat's fall against the bar, and each stage against its spread;
- the held-out panels (validation2's six, the control mixtures, the APL16 somata with APL on and off; the kiwi mixtures
  beside, gating nothing): the arm's and the family's strength errors against all the panel's flies on the part, the
  spread the SD over the family's eight wirings on the part;
- kept as scored, and marked: rule 3's guard (every view) at megamat's stages, and at a held-out panel unless breadth is
  re-read there on that part (disco's re-read reading, through `reread_part_errors` once it exists); the permuted
  control's fall (its runs' parts are not saved); the reasons that do not depend on the odors (a bound, a realism band,
  a failed hold, reads stopped); the price on the APL effect;
- E141's comparisons with A1 and its added classes ("stands in", "does more than A1") and E136's "adds" beside A0,
  recomputed the same way.

The parts (disco's draws, fixed by the lock): the whole panels (the identity: every class as scored, every value
within IDENTITY_TOL of the class table's); one odor left out, one panel at a time (megamat's four stages together, the
APL16 panel's two conditions together, every other held-out reading alone, and at a mixture panel the mixture with all
its dilutions), in the part's own view and, beside, in the entries' view and (the held-out panels) by the re-read
reading's strength; and the two-thirds draws (every panel on its part at once), in the part's own view.

Where the errors come from: disco's loaders of the saved per-odor parts (`rows_errors`, behind `strength_errors`):
E148's settings views at megamat (all eight wirings, 'all' and E136's split's halves by their own readings), part A's
views at the held-out somata (all eight wirings). A reading whose saved parts are not written yet is kept as scored
while whole and not read on its parts, and the run says so ('not_saved'); such a run is partial.

The classes (the entry's, fixed beforehand): "a class stands through the odors" when its strength parts give the class
as scored on every one-odor-left-out part; otherwise it "turns with an odor", named as a lead, with its share of the
two-thirds draws that give the class as scored (as E143 gives shares). Beside, per comparison: its sign and its flag
(megamat's fall beyond the bar, a stage or a panel beyond its spread) on every one-odor-left-out part and on the
two-thirds draws. Outcome (h): a "holds" as scored turns with one odor left out. No class as scored changes; a class
whose identity fails gets no class through the odors. CHOICES lists the readings where the entry is silent.

Outputs (disco's `results_dir()`): part_b_identity.csv, part_b_classes.csv (every class on every part),
part_b_statistics.csv (per class and comparison), part_b_summary.csv and part_b_summary.json (per class: stands through
the odors, its leads and its share of the two-thirds draws; outcome (h)), part_b_comparisons.parquet (every comparison
on every part) and provenance_part_b.json; a run that is not final with the suffix '_partial' or
'_provisional_<held-out source>' (`part_b`). Every table has a `key` column of ASCII row names.

Part B's re-read (`--part reread_b`): where step 0's re-read check missed, the held-out somata on every part are read
by the re-read reading (the lock's rule). disco's re-reads hold the one-odor-left-out parts on T; part B re-reads, with
disco's `reread` (mode 'part'), claims and unit files, the 200 two-thirds draws at the five held-out readings for every
saved setting on T, and for the family and the points read on S also on S with the one-odor-left-out parts there
(results/E152_odor_sampling/reread/part_b/u<index>.parquet, which disco's `reread_table` reads too).

Usage (from the repository root; needs E152's committed lock):
    ./venv/bin/python -u -m experiments.E152_classes_by_odors --part reread_b_counts --shard 0/8   # CPU-hours, no run
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E152_classes_by_odors --part reread_b \\
        --shard k/n --jobs J
    ./venv/bin/python -u -m experiments.E152_classes_by_odors --part part_b
    ./venv/bin/python -u -m experiments.E152_classes_by_odors --part part_b --groups megamat --no-two-thirds  # partial
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E152_odor_sampling as P
from kcq import harness as H

SCRIPT = 'experiments/E152_classes_by_odors.py'
FAMILY = 'family'
A1 = 'E136:A1'
A0 = 'E136:A0'
STAGES: Tuple[str, ...] = P.MEGAMAT_STAGES
DOWNSTREAM: Tuple[str, ...] = ('pn_bouton', 'kc_claw', 'kc_soma')     # E136's 'downstream': after the PN dendrites
WIRINGS, T_WIRINGS = P.WIRINGS, P.T_WIRINGS
MEGAMAT = 'megamat'
HALVES: Tuple[str, ...] = ('a', 'b')        # E136's split: a its fit half, b its held-out half
SPREAD_HALF = 'b'                           # every class table took E136's spreads (the family against half b)
# the class tables' held-out panel keys and disco's readings
HOLDS_PANELS: Dict[str, str] = {'validation2/validation2/on': 'validation2/k', 'mixtures/cmix/on': 'cmix',
                                'apl16/apl16/on': 'apl16/on', 'apl16/apl16/off': 'apl16/off'}
BESIDE_PANELS: Dict[str, str] = {'mixtures/kmix/on': 'kmix'}
PANEL_READINGS: Dict[str, str] = {**HOLDS_PANELS, **BESIDE_PANELS}
# one odor left out, one panel at a time: the readings that leave out the same odor ('megamat' is the four stages)
# (the APL16 somata with APL on and off share the APL16 panel's parts, the lock's JUDGMENTS 15)
LEAVE_OUT_GROUPS: Dict[str, Tuple[str, ...]] = {
    MEGAMAT: (MEGAMAT,), 'validation2/k': ('validation2/k',), 'cmix': ('cmix',), 'apl16': ('apl16/on', 'apl16/off'),
    'kmix': ('kmix',)}
# the held-out somata on a part: 'saved' (the saved parts in the part's own view, disco's rows_errors) or 'reread'
# (disco's re-read reading, the flies' curve and noise set on the part); the lock's rule: where step 0's re-read check
# misses, the held-out somata are re-read on every draw
HELDOUT_SOURCES: Tuple[str, ...] = ('saved', 'reread')
# a row's mode: (the view, the held-out source) ('run' the run's own held-out source); 'own' decides
MODE_SPECS: Dict[str, Tuple[str, str]] = {'own': ('own', 'run'), 'entries': ('entries', 'saved'),
                                          'reread': ('own', 'reread'), 'own_view': ('own', 'saved')}
SOURCE_LABELS: Dict[str, str] = {'saved': 'saved parts, own view', 'reread': 're-read on the part'}
# the identity's tolerance: the class tables' values recomputed from the saved parts by another code path (the lock's
# JUDGMENTS 14: E143's and E151's rows at 1e-9; E148's rescore identity 1e-9)
IDENTITY_TOL = 1e-9
# the class tables: (table, path under <shared>/results/, the key holding the records)
CLASS_TABLES: Tuple[Tuple[str, Tuple[str, ...], str], ...] = (
    ('E136', ('E136_stage_population_fit', 'measure_strength', 'classes.json'), 'classes'),
    ('E139', ('E139_normalization_ladder', 'classes.json'), 'classes'),
    ('E141', ('E141_kckc_rise_forms', 'classes.json'), 'classes'),
    ('E145', ('E145_stage_fit_replication', 'classes.json'), 'cells'),
    ('E149', ('E149_two_view_picks', 'classes.json'), 'picks'),
)
# a classed point's name at the held-out somata where it differs from its megamat name: E145's A1 cell is E136's A1
# (the same runs; E150's saved settings hold it as E136:A1), checked by the identity
PANEL_NAME_OF: Dict[str, str] = {'E145_A1': A1}
REASONS_RECOMPUTED: Tuple[str, ...] = ('no better than the permuted control', 'reads missing')
NOT_READ = 'not read'
CHOICES: Tuple[str, ...] = (
    "the classes recomputed: every record of the five class tables (E136's measure_strength, E139's, E141's, E145's "
    "cells and E149's picks); its class as scored is 'cls' (E149's cls_final beside, the same for every pick)",
    "the reference on megamat: the class's read half (E136, E139 and E141 E136's held-out half b; E145's and E149's "
    "cells their read_half) by its own reading, as scored; the spreads every table took are E136's (the family against "
    "half b), so on a part the spreads are the family's eight wirings against half b on that part",
    "the held-out panels: against all the panel's flies (E136's score_panels; validation2 the six, disco's "
    "'validation2/k'); the spread the family's eight wirings on the part",
    "a spread on a part needs the family on all eight wirings there; where the saved parts lack them the spread is the "
    "class table's, marked 'spread as scored'",
    "a classed point with no saved parts at a reading is kept as scored there while that reading is whole, and is "
    "'not read' on its parts (E149's picks at megamat: their megamat parts are not saved, the entry's 'what it leaves "
    "open')",
    "the guard: megamat's breadth is never re-read, so the guard at the stages is kept as scored on every part; at a "
    "held-out panel it is recomputed only where disco's re-read reading gives every view on that part "
    "(`reread_part_errors(reading, odors)`, all-view errors per name and wiring), else kept as scored; both marked",
    "the permuted control's fall stays as scored (0.040; its runs' parts are not saved); 'no better than the permuted "
    "control' is read again with the arm's fall on the part against it",
    "one odor left out, one panel at a time: megamat's 17 odors at all four stages at once; validation2's six, the "
    "control mixtures and the kiwi mixtures each alone (disco's `leave_one_out`, with the mixture and its dilutions at "
    "the mixture panels); the APL16 panel's odor out of both conditions at once (the lock's JUDGMENTS 15); the other "
    "readings whole",
    "the two-thirds draws are disco's `two_thirds()` (every panel on its part at once, the APL16 conditions on one)",
    "the entries' view is read beside on the one-odor-left-out parts; the part's own view decides",
    "beside, on the held-out panels' one-odor-left-out parts: the classes with the panel's strength from disco's "
    "re-read reading ('part' mode, the flies' curve and noise set on the part; mode 'reread'), on T only, so the "
    "spread there is the class table's and a class read on S is not read; it decides nothing (step 0's re-read check, "
    "the lock's (j), says how far the two readings agree)",
    "\"a class stands through the odors\": the class as scored on every one-odor-left-out part read in the part's own "
    "view; a part where the class is not read leaves it undecided ('stands on the parts read'); the two-thirds share "
    "is "
    "over the draws on which the class is read",
    "outcome (h): a class scored 'holds' whose identity passes and which turns with one odor left out",
)


# ---------------------------------------------------------------------------
# the class records

@dataclass
class ClassRecord:
    """One class of a class table, with what its recomputation reads.

    Attributes:
        table: 'E136', 'E139', 'E141', 'E145' or 'E149'.
        arm: its name in the table (an arm, a variant, a cell or a pick).
        name: the model's name in the saved parts at megamat ('E136:A1', 'E145_X', 'E149_Fe86', ...).
        panel_name: its name at the held-out somata.
        wirings: the wirings it is read on.
        half: the half of E136's split it is read against at megamat ('a' or 'b').
        rec: the record E136's `classify` gave (megamat, stages, panels, panels_beside, guard, reasons, cls, ...).
        extra: E141's comparisons with A1 and its added classes (against_a1, stands_in, does_more_than_a1).
    """
    table: str
    arm: str
    name: str
    panel_name: str
    wirings: Tuple[str, ...]
    half: str
    rec: dict
    extra: dict = field(default_factory=dict)

    @property
    def key(self) -> str:
        return f'{self.table}_{self.arm}'

    @property
    def cls_scored(self) -> str:
        return str(self.rec.get('cls'))


def setting_of(table: str, arm: str) -> str:
    """The saved setting of a class table's arm (E143's `setting_of`): 'A1' and E136's arms E136's, E139's names
    E139's (E141's B and K among them), E141's own variants E141's, the unrefitted family 'family'."""
    if arm == FAMILY:
        return FAMILY
    if arm == 'A1' or table == 'E136':
        return f'E136:{arm}'
    if arm in ('B_inhadd1000', 'K_inhadd1000') or table == 'E139':
        return f'E139:{arm}'
    return f'E141:{arm}'


def class_records(tables: Mapping[str, dict]) -> List[ClassRecord]:
    """Every class of the loaded class tables (`tables`: table -> its classes.json), in CLASS_TABLES' order."""
    out: List[ClassRecord] = []
    for table, _, kind in CLASS_TABLES:
        tab = tables.get(table)
        if tab is None:
            continue
        for arm, r in tab[kind].items():
            if kind == 'classes':
                name = setting_of(table, arm)
                extra = {k: r[k] for k in ('against_a1', 'stands_in', 'does_more_than_a1') if k in r}
                out.append(ClassRecord(table, arm, name, PANEL_NAME_OF.get(name, name), tuple(T_WIRINGS), 'b',
                                       dict(r), extra))
            else:
                rec = dict(r.get('cls') or {})
                name = str(r['variant'])
                out.append(ClassRecord(table, arm, name, PANEL_NAME_OF.get(name, name), tuple(r['read_wirings']),
                                       str(r['read_half']), rec))
    return out


def load_tables() -> Dict[str, dict]:
    """The five class tables as scored (CLASS_TABLES)."""
    return {t: json.loads(table_path(t).read_text()) for t, _, _ in CLASS_TABLES}


def table_path(table: str) -> Path:
    parts = dict((t, p) for t, p, _ in CLASS_TABLES)[table]
    return H.shared_dir() / 'results' / Path(*parts)


# ---------------------------------------------------------------------------
# the source of the errors on a part

Errors = Callable[[str, Tuple[str, ...], str, str], pd.Series]


@dataclass
class Source:
    """Where part B reads its errors and its parts.

    Attributes:
        errors: (reading, odors, half, mode) -> Series of strength errors indexed by (name, wiring): disco's
            `part_errors` (half 'all' or 'sub:<indices>').
        odors: per reading, the whole panel's odors.
        halves: per megamat stage, {'a': 'sub:<E136's fit half>', 'b': 'sub:<its held-out half>'}.
        leave_one_out: reading -> [(label, part)] (disco's).
        two_thirds: () -> [{reading: part}] (disco's).
        guard: (reading, odors) -> Series of all-view errors indexed by (name, wiring) where breadth is re-read on that
            part, else None.
        reread: (reading, odors) -> Series of the re-read reading's strength errors on that part (beside: mode
            'reread'), else None.
    """
    errors: Errors
    odors: Mapping[str, Tuple[str, ...]]
    halves: Mapping[str, Mapping[str, str]]
    leave_one_out: Callable[[str], List[Tuple[str, Tuple[str, ...]]]]
    two_thirds: Callable[[], List[Dict[str, Tuple[str, ...]]]]
    guard: Optional[Callable[[str, Tuple[str, ...]], Optional[pd.Series]]] = None
    reread: Optional[Callable[[str, Tuple[str, ...]], Optional[pd.Series]]] = None


def _megamat_reading(stage: str) -> str:
    return f'megamat/{stage}'


def _as_series(e: pd.DataFrame, col: str = 'strength') -> pd.Series:
    idx = pd.MultiIndex.from_arrays([e.index.get_level_values('name').astype(str),
                                     e.index.get_level_values('wiring').astype(str)], names=['name', 'wiring'])
    return pd.Series(e[col].to_numpy(dtype=float), index=idx)


# ---------------------------------------------------------------------------
# E149's picks at megamat (not in E148's settings views): read once from their saved runs

E149 = 'E149_two_view_picks'
E149_VIEWS = 'part_b_e149_megamat_views.parquet'
VIEW_PARTS: Tuple[str, ...] = P.STRENGTH_PARTS + P.SHARING_PARTS + ('breadth/bins',)


def e149_readings() -> Dict[str, Dict[str, Tuple[int, ...]]]:
    """Per megamat stage the readings E148's settings views hold for E136's classes: all the stage's flies and each
    half of E136's split by its own flies ('sub:<indices>')."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    out = {}
    for st in STAGES:
        n = len(M.stage_flies(st).flies)
        fit, held = E143m.e136_split(n)
        out[st] = {'all': tuple(range(n)), M.sub_name(fit): tuple(sorted(fit)), M.sub_name(held): tuple(sorted(held))}
    return out


def e149_pick_runs(pick: str, record: Mapping) -> Dict[str, object]:
    """A pick's saved megamat runs on its held read wirings (its class record's 'megamat_held', else its read
    wirings), from E149's step folders (outputs/E149_two_view_picks/ and data/model_outputs/E149_two_view_picks/,
    step<k>/<pick>/megamat/<wiring>/, E134's step-3 layout); FileNotFoundError if one is missing."""
    from kcq import stage_readings as R
    step = int(record['step'])
    out = {}
    for w in list(record.get('megamat_held') or record['read_wirings']):
        rel = Path(f'step{step}') / pick / 'megamat' / w
        dirs = [d for d in (H.HERE / 'outputs' / E149 / rel, H.shared_dir() / 'data' / 'model_outputs' / E149 / rel)
                if d.exists()]
        if not dirs:
            raise FileNotFoundError(f'{E149} {rel}: no saved run')
        out[w] = R.load_step3_run(f'{pick}_megamat_{w}', dirs=dirs)
    return out


def e149_megamat_views(picks: Mapping[str, Mapping], path: Optional[Path] = None,
                       log: Optional[Callable[[str], None]] = None) -> pd.DataFrame:
    """E149's picks read once at megamat's four stages (E148's `read_views`: E134's default reading, each reading of
    `e149_readings`, the model's parts against all the stage's flies' reference, E136's seed index of the wiring), from
    their saved runs (`e149_pick_runs`): long rows in E148's settings layout (name 'E149_<pick>', wiring, reading,
    stage, part, entry, value), saved once to results/E152_odor_sampling/part_b_e149_megamat_views.parquet and read
    from there afterwards."""
    from experiments import E148_megamat_other_views as M
    path = (P.results_dir() / E149_VIEWS) if path is None else Path(path)
    if path.exists():
        return pd.read_parquet(path)
    readings = e149_readings()
    rows = []
    for pick, rec in picks.items():
        t0 = time.time()
        runs = e149_pick_runs(pick, rec)
        rows.append(M.read_views(runs, f'E149_{pick}', readings=readings))
        if log is not None:
            log(f'E152 part B: E149 {pick} read at megamat on {len(runs)} wirings, {time.time() - t0:.0f} s')
    df = pd.concat(rows, ignore_index=True)
    df = df[df['part'].isin(list(VIEW_PARTS))].reset_index(drop=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)
    return df


def views_table(views: pd.DataFrame, stage: str) -> 'P.Table':
    """A megamat stage's Table (disco's `megamat_table` shape: the flies' parts from E148's, the model's rows (name,
    wiring, half) x entries per part) from long rows in E148's settings layout (E149's picks)."""
    base = P.megamat_table(stage)
    x = views[views['stage'].astype(str) == stage]
    x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str), half=x['reading'].astype(str),
                 name=x['name'].astype(str), wiring=x['wiring'].astype(str))
    wide = x.pivot_table(index=['name', 'wiring', 'half'], columns='col', values='value', aggfunc='first',
                         observed=True).reset_index()
    mp = P._split_wide(wide, ['name', 'wiring', 'half'])
    mp = {q: df.reindex(columns=base.fly_parts[q].columns) for q, df in mp.items() if q in base.fly_parts}
    return P.Table(fly_parts=base.fly_parts, model_parts=mp, rows=next(iter(mp.values())).index, flies=base.flies,
                   odors=base.odors)


def table_errors(t: 'P.Table', odors: Sequence[str], half: str = 'all', mode: str = 'own') -> pd.Series:
    """Strength errors of a Table's rows on a part (disco's `rows_errors` on a given table): the half's rows, the
    half's mean in all the flies' units on the part."""
    sel = t.rows.get_level_values('half') == str(half)
    mp = {q: df[sel] for q, df in t.model_parts.items() if q.startswith('strength/')}
    mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    whole = set(odors) == set(t.odors)
    pv = P.part_view(t.fly_parts, mp, list(odors) if not whole else list(t.odors), views=('strength',), mode=mode,
                     fly_weights=P.half_weights(t, half), whole=whole)
    return _as_series(pv.errors)


def strength_errors(reading: str, odors: Sequence[str], half: str = 'all', mode: str = 'own',
                    extra: Optional[Mapping[str, 'P.Table']] = None) -> pd.Series:
    """The one place part B reads the saved parts: disco's `rows_errors` on strength (E148's settings views at megamat,
    part A's views at the held-out somata), with the rows of `extra` (per megamat stage a Table: E149's picks) beside,
    as a Series indexed by (name, wiring)."""
    e = _as_series(P.rows_errors(reading, list(odors), half=half, views=('strength',), mode=mode))
    rd = P.READINGS[reading]
    if extra and rd.panel == MEGAMAT and rd.stage in extra:
        x = table_errors(extra[rd.stage], odors, half, mode)
        e = pd.concat([e, x[~x.index.isin(e.index)]])
    return e


def part_b_unit_files() -> List[Path]:
    """Part B's own re-read units (results/E152_odor_sampling/reread/part_b/u<index>.parquet), which disco's
    `reread_table` leaves out since 01191b2."""
    d = Path(P.results_dir()) / 'reread' / REREAD_B_KIND
    return sorted(d.glob('u*.parquet')) if d.is_dir() else []


def reread_rows() -> Optional[pd.DataFrame]:
    """The re-read reading's rows against all the flies (half 'all'; name, wiring, reading, part, strength, sharing,
    breadth, all): disco's `reread_table` (--part reread's one-odor-left-out parts and first 20 splits, every unit of
    --part reread_draws, and part B's own units under results/E152_odor_sampling/reread/part_b/); None while none is
    written."""
    try:
        x = P.reread_table()
    except FileNotFoundError:
        return None
    # disco's reread_table reads its own kinds' folders only since 01191b2, so part B's own units are added here
    fs = part_b_unit_files()
    if fs:
        x = pd.concat([x] + [pd.read_parquet(f) for f in fs], ignore_index=True)
        for c in ('name', 'wiring', 'reading', 'part', 'half'):
            if c in x.columns:
                x[c] = x[c].astype(str)
        x = x.drop_duplicates([c for c in ('name', 'wiring', 'reading', 'part', 'half') if c in x.columns],
                              keep='first')
    if 'half' in x.columns:
        x = x[x['half'].astype(str) == P.HALF_ALL]
    return x


def _odor_key(od) -> Tuple[str, ...]:
    if isinstance(od, str):
        od = od.split('+')
    return tuple(sorted(str(o) for o in od))


def part_odors(reading: str, label: str, draws: Optional[List[Dict[str, Tuple[str, ...]]]] = None
               ) -> Optional[Tuple[str, ...]]:
    """A re-read part's odors from its label: 'loo:<odor>' / 'loo:mixture' (`leave_one_out`), 'split<i>:a|b'
    (`halves`), 'two_thirds<i>' (the i-th of `two_thirds()`), 'whole', 'size<s>:<k>' (`by_size`); None otherwise."""
    if label == 'whole':
        return tuple(P.reading_odors(reading))
    if label.startswith('loo:'):
        return dict(P.leave_one_out(reading)).get(label[4:])
    if label.startswith('two_thirds'):
        d = P.two_thirds() if draws is None else draws
        i = int(label[len('two_thirds'):])
        return tuple(d[i][reading]) if 0 <= i < len(d) else None
    if label.startswith('split') and ':' in label:
        i, h = label[len('split'):].split(':')
        sp = P.halves(reading)
        return tuple(sp[int(i)][0 if h == 'a' else 1]) if int(i) < len(sp) else None
    if label.startswith('size') and ':' in label:
        sz, k = label[len('size'):].split(':')
        bs = P.by_size(reading, int(sz))
        return tuple(bs[int(k)]) if int(k) < len(bs) else None
    return None


def reread_lookup(column: str = 'all', rows: Optional[pd.DataFrame] = None
                  ) -> Optional[Callable[[str, Tuple[str, ...]], Optional[pd.Series]]]:
    """A column of the re-read reading ('part' mode: the flies' curve and noise set on the part; 'all' the three views'
    error, the guard's, or 'strength') per held-out reading and part against all the flies, found by the part's odors:
    the rows' 'odors' column ('+'-joined) where given, else their label (`part_odors`). None while no re-read is
    written."""
    x = reread_rows() if rows is None else rows
    if x is None or not len(x):
        return None
    x = x.assign(name=x['name'].astype(str), wiring=x['wiring'].astype(str), reading=x['reading'].astype(str),
                 part=x['part'].astype(str))
    draws = None
    lab: Dict[Tuple[str, str], Optional[Tuple[str, ...]]] = {}
    for r, lb in set(zip(x['reading'], x['part'])):
        if r not in P.READINGS:
            continue
        if lb.startswith('two_thirds') and draws is None:
            draws = P.two_thirds()
        od = part_odors(r, lb, draws)
        lab[(r, lb)] = _odor_key(od) if od is not None else None
    keys = [lab.get((r, lb)) for r, lb in zip(x['reading'], x['part'])]
    if 'odors' in x.columns:
        keys = [_odor_key(o) if isinstance(o, str) and o else k for o, k in zip(x['odors'], keys)]
    x = x.assign(_key=keys)
    x = x[x['_key'].notna()]
    groups = {k: g.drop_duplicates(['name', 'wiring']) for k, g in x.groupby(['reading', '_key'], sort=False)}

    def lookup(reading: str, od: Tuple[str, ...]) -> Optional[pd.Series]:
        g = groups.get((reading, _odor_key(od)))
        if g is None or not len(g):
            return None
        return pd.Series(g[column].to_numpy(dtype=float),
                         index=pd.MultiIndex.from_arrays([g['name'], g['wiring']], names=['name', 'wiring']))
    return lookup


def reread_guard(rows: Optional[pd.DataFrame] = None) -> Optional[Callable[[str, Tuple[str, ...]],
                                                                           Optional[pd.Series]]]:
    """The guard's all-view errors where disco's re-read reading is saved (`reread_lookup('all')`)."""
    return reread_lookup('all', rows)


def default_source(tables: Optional[Mapping[str, dict]] = None,
                   log: Optional[Callable[[str], None]] = None) -> Tuple[Source, dict]:
    """disco's functions: `rows_errors` (`strength_errors`, cached per reading, odors, half and mode; a reading whose
    saved parts are not written yet reads as not saved, so that it is kept as scored while whole and not read on its
    parts), E149's picks at megamat from their saved runs (`e149_megamat_views`; kept as scored, with the reason, if
    they cannot be read), `reading_odors`, E136's split of each megamat stage's flies (`reading_flies`),
    `leave_one_out`, `two_thirds`, and the guard where the re-read reading is saved (`reread_guard`). Returns (the
    source, a record of what it read: the readings found missing, E149's picks, the guard)."""
    from experiments import E143_megamat_fly_sampling as E143m
    cache: Dict[tuple, pd.Series] = {}
    info = dict(errors="disco's rows_errors (E152_odor_sampling), strength", missing=[])
    extra: Dict[str, 'P.Table'] = {}
    picks = ((tables or {}).get('E149') or {}).get('picks') or {}
    if picks:
        try:
            v = e149_megamat_views(picks, log=log)
            extra = {st: views_table(v, st) for st in STAGES}
            info['e149_megamat'] = f'read from their saved runs ({E149_VIEWS}): {sorted(set(v["name"]))}'
        except Exception as e:      # kept as scored at megamat, with the reason
            info['e149_megamat'] = f'kept as scored: their megamat runs could not be read ({type(e).__name__}: {e})'
        if log is not None:
            log(f"E152 part B: E149's picks at megamat: {info['e149_megamat']}")

    def errors(reading: str, odors: Tuple[str, ...], half: str, mode: str) -> pd.Series:
        k = (reading, tuple(odors), half, mode)
        if k not in cache:
            try:
                cache[k] = strength_errors(reading, odors, half, mode, extra)
            except FileNotFoundError as e:
                if reading not in info['missing']:
                    info['missing'].append(reading)
                    print(f'E152 part B: {reading} not saved yet ({e}); kept as scored where whole', flush=True)
                cache[k] = pd.Series(dtype=float, index=pd.MultiIndex.from_tuples([], names=['name', 'wiring']))
        return cache[k]

    readings = [_megamat_reading(s) for s in STAGES] + list(PANEL_READINGS.values())
    odors = {r: tuple(P.reading_odors(r)) for r in readings}
    halves = {}
    for s in STAGES:
        fit, held = E143m.e136_split(len(P.reading_flies(_megamat_reading(s))))
        halves[s] = {'a': P.E150.sub_name(fit), 'b': P.E150.sub_name(held)}
    rows = reread_rows()
    guard = reread_guard(rows)
    info['guard'] = ("re-read ('part' mode) at the held-out panels where re-read on the part, on T; the guard's spread "
                     'as scored' if guard is not None else 'kept as scored everywhere (no re-read saved yet)')
    info['reread_parts'] = (dict(rows=int(len(rows)), readings=sorted(set(rows['reading'].astype(str))),
                                 parts=int(rows[['reading', 'part']].drop_duplicates().shape[0]),
                                 part_b_units=int(len(list((P.results_dir() / 'reread' / REREAD_B_KIND).glob(
                                     'u*.parquet')))) if (P.results_dir() / 'reread' / REREAD_B_KIND).is_dir() else 0)
                            if rows is not None else None)
    return Source(errors=errors, odors=odors, halves=halves, leave_one_out=P.leave_one_out, two_thirds=P.two_thirds,
                  guard=guard, reread=reread_lookup('strength', rows)), info


# ---------------------------------------------------------------------------
# part B's re-read (step 0's re-read check missed: the held-out somata re-read on every draw), sharded as disco's

REREAD_B_KIND = 'part_b'
HELDOUT_INPUT_OF: Dict[str, str] = {'validation2/k': 'validation2', 'cmix': 'mixtures', 'kmix': 'mixtures',
                                    'apl16/on': 'apl16', 'apl16/off': 'apl16'}


def reread_b_wirings(tables: Optional[Mapping[str, dict]] = None) -> Dict[str, Tuple[str, ...]]:
    """Per saved setting at the held-out somata (disco's SETTINGS) the wirings part B re-reads: T for every one, and
    all eight for the family (its spreads on a part) and for every classed point read on S at the held-out panels
    (E145's and E149's cells with S read wirings)."""
    tables = load_tables() if tables is None else tables
    s_names = {FAMILY}
    for cr in class_records(tables):
        if set(cr.wirings) & set(P.S_WIRINGS) and cr.panel_name in set(P.SETTINGS):
            s_names.add(cr.panel_name)
    return {n: (tuple(P.WIRINGS) if n in s_names else tuple(T_WIRINGS)) for n in P.SETTINGS}


def disco_parts() -> Dict[str, set]:
    """Per held-out reading the parts disco's re-reads already hold against all the flies on every saved setting on T
    (`reread_parts`: the one-odor-left-out parts and the first 20 splits; the 'odor' kind's whole panel, later splits
    and by-size parts), as odor keys."""
    out = {}
    for r in HELDOUT_INPUT_OF:
        keys = {_odor_key(pt) for _, pt in P.reread_parts(r)}
        keys |= {_odor_key(it.odors) for it in P.reread_items('odor', r) if it.half == P.HALF_ALL}
        out[r] = keys
    return out


def reread_b_items(inp: str, wiring: str) -> List['P.ReadItem']:
    """Part B's re-reads of one held-out input on one wiring, against all the flies: the two-thirds draws at each of
    the input's held-out readings ('two_thirds<i>'), and on an S wiring also every one-odor-left-out part ('loo:<odor>',
    which disco's --part reread holds on T only); on T without the parts disco's re-reads already hold
    (`disco_parts`)."""
    have = disco_parts() if wiring in T_WIRINGS else {}
    draws = P.two_thirds()
    out = []
    for r in [r for r, i in HELDOUT_INPUT_OF.items() if i == inp]:
        seen = set(have.get(r, set()))
        parts = [(f'two_thirds{i}', tuple(d[r])) for i, d in enumerate(draws)]
        if wiring not in T_WIRINGS:
            parts = [(f'loo:{lab}', tuple(pt)) for lab, pt in P.leave_one_out(r)] + parts
        for lab, pt in parts:
            k = _odor_key(pt)
            if k in seen:
                continue
            seen.add(k)
            out.append(P.ReadItem(r, lab, pt, P.HALF_ALL, None))
    return out


def reread_b_units(tables: Optional[Mapping[str, dict]] = None) -> List['P.Unit']:
    """Part B's units, in a fixed order: per group (a saved setting, a held-out input and a wiring: one run loaded) its
    items (`reread_b_items`) in chunks of at most disco's UNIT_SIZE (one output file, results/E152_odor_sampling/
    reread/part_b/u<index>.parquet, and one claim each, disco's `claim`); cached."""
    key = ('units', REREAD_B_KIND)
    if key not in _B:
        ws = reread_b_wirings(tables)
        items: Dict[Tuple[str, str], list] = {}
        out, g = [], 0
        for name in P.SETTINGS:
            for inp in ('validation2', 'mixtures', 'apl16'):
                for w in ws[name]:
                    if (inp, w) not in items:
                        items[(inp, w)] = reread_b_items(inp, w)
                    its = items[(inp, w)]
                    for c in range(0, len(its), P.UNIT_SIZE):
                        out.append(P.Unit(len(out), REREAD_B_KIND, g, name, inp, w, c // P.UNIT_SIZE,
                                          its[c:c + P.UNIT_SIZE]))
                    g += 1
        _B[key] = out
    return _B[key]


_B: Dict[object, object] = {}


def reread_b_shards(n: int, units: Optional[Sequence['P.Unit']] = None) -> Tuple[List[List[int]], List[float]]:
    """Part B's groups dealt into `n` shards of nearly equal cost (disco's REREAD_SECONDS per re-read of each input):
    largest first, each to the least loaded shard so far (disco's `shard_groups`); the same on every host. Returns (per
    shard its groups, per shard its seconds)."""
    units = reread_b_units() if units is None else units
    cost: Dict[int, float] = {}
    for u in units:
        cost[u.group] = cost.get(u.group, 0.0) + P.REREAD_SECONDS[u.input] * len(u.items)
    load = [0.0] * int(n)
    out: List[List[int]] = [[] for _ in range(int(n))]
    for gi in sorted(cost, key=lambda x: (-cost[x], x)):
        k = min(range(int(n)), key=lambda x: (load[x], x))
        out[k].append(gi)
        load[k] += cost[gi]
    return [sorted(x) for x in out], load


def reread_b_counts(n_shards: Optional[int] = None) -> dict:
    """Part B's re-read: groups, units, re-reads and CPU-hours (disco's REREAD_SECONDS, measured on disco), by input and
    wiring set, the units done, and with `n_shards` the largest shard's CPU-hours."""
    us = reread_b_units()
    d = P.results_dir() / 'reread' / REREAD_B_KIND
    have = {f.name for f in d.glob('u*.parquet')} if d.is_dir() else set()
    sec = sum(P.REREAD_SECONDS[u.input] * len(u.items) for u in us)
    by = {}
    for u in us:
        k = f"{u.input}/{'T' if u.wiring in T_WIRINGS else 'S'}"
        b = by.setdefault(k, dict(units=0, reads=0, cpu_hours=0.0))
        b['units'] += 1
        b['reads'] += len(u.items)
        b['cpu_hours'] += P.REREAD_SECONDS[u.input] * len(u.items) / 3600
    out = dict(groups=len({u.group for u in us}), units=len(us), reads=int(sum(len(u.items) for u in us)),
               cpu_hours=round(sec / 3600, 2),
               by={k: dict(v, cpu_hours=round(v['cpu_hours'], 2)) for k, v in by.items()},
               done=int(sum(f'u{u.index:05d}.parquet' in have for u in us)),
               seconds_per_reread=dict(P.REREAD_SECONDS))
    if n_shards:
        out['largest_shard_cpu_hours'] = round(max(reread_b_shards(n_shards, us)[1]) / 3600, 2)
    return out


def _reread_b_worker(args) -> List[dict]:
    """One process's share of a shard (disco's `_shard_worker` on part B's units): the shard's groups at positions j,
    j + jobs, ...; each unit skipped where its output exists or another process holds its claim (disco's `claim`), else
    re-read (disco's `run_unit`: `reread` in mode 'part') and written atomically."""
    k, n, j, jobs = args
    units = reread_b_units()
    mine = set(reread_b_shards(n, units)[0][k][j::jobs])
    done = []
    for u in units:
        if u.group not in mine:
            continue
        if P.unit_path(u).exists() or not P.claim(u):
            continue
        done.append(P.run_unit(u))
        print(json.dumps(dict(kind=REREAD_B_KIND, **done[-1])), flush=True)
    return done


def part_reread_b(jobs: int = 1, shard: str = '0/1') -> dict:
    """Part B's re-read (`reread_b_units`), sharded as disco's --part reread_draws: `shard` 'k/n' takes the shard's
    groups (`reread_b_shards`), `jobs` processes share them; every unit claimed (results/E152_odor_sampling/claims/
    reread_part_b/) and written to results/E152_odor_sampling/reread/part_b/u<index>.parquet. Only on the committed
    lock and once step 0's re-read check has missed."""
    lock = P.require_lock()
    s0 = P.require_step0()
    if (s0.get('reread_check') or {}).get('passed'):
        raise RuntimeError("step 0's re-read check passed: part B reads the saved parts, nothing to re-read")
    k, n = (int(x) for x in str(shard).split('/'))
    reread_b_units()
    commits = H.code_commits()
    t0 = time.time()
    args = [(k, n, j, max(1, int(jobs))) for j in range(max(1, int(jobs)))]
    rows: List[dict] = []
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(int(jobs)) as pool:
            for r in pool.imap_unordered(_reread_b_worker, args):
                rows += r
    else:
        rows += _reread_b_worker(args[0])
    rec = dict(part='reread_b', shard=shard, jobs=int(jobs), units=len(rows), reads=int(sum(r['rows'] for r in rows)),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               counts=reread_b_counts(), script=SCRIPT, **commits)
    _write_json(P.results_dir() / 'reread' / REREAD_B_KIND / f'shard_{k}of{n}_{_host()}_{os.getpid()}.json', rec)
    return dict(units=rec['units'], reads=rec['reads'], seconds=rec['seconds'], counts=rec['counts'])


def smoke_reread_b(n_items: int = 2) -> dict:
    """A smoke test of part B's re-read on real runs, writing nothing: the first `n_items` items of the first unit
    of each input (one T and, for the family, one S wiring), re-read by disco's `reread` (mode 'part'), with timings."""
    out = []
    seen = set()
    for u in reread_b_units():
        key = (u.input, u.wiring in T_WIRINGS)
        if key in seen or u.chunk:
            continue
        seen.add(key)
        t0 = time.time()
        run = P._setting_runs(u.name, u.input, [u.wiring])[u.wiring]
        t1 = time.time()
        for it in u.items[:int(n_items)]:
            t2 = time.time()
            _, sc = P.reread(run, u.wiring, it.reading, it.odors, half=it.idx, mode='part')
            out.append(dict(unit=u.index, name=u.name, input=u.input, wiring=u.wiring, reading=it.reading,
                            part=it.part, n_odors=len(it.odors), strength=sc.views.get('strength'), all=sc.error,
                            load_seconds=round(t1 - t0, 2), seconds=round(time.time() - t2, 3)))
    return dict(rows=out)


# ---------------------------------------------------------------------------
# the parts

@dataclass(frozen=True)
class Part:
    """One part of the panels' odors.

    Attributes:
        kind: 'whole', 'leave_one_out' or 'two_thirds'.
        group: the panel whose odor is left out (LEAVE_OUT_GROUPS' key), 'all' for a two-thirds draw, '' for whole.
        label: the odor left out ('mixture': the mixture with its dilutions), 'draw<i>', or 'all'.
        draw: the two-thirds draw's index (-1 otherwise).
        assign: per reading on a part ('megamat' for the four stages), its odors; readings not named are whole.
    """
    kind: str
    group: str
    label: str
    draw: int
    assign: Tuple[Tuple[str, Tuple[str, ...]], ...]

    @property
    def assignment(self) -> Dict[str, Tuple[str, ...]]:
        return dict(self.assign)


def part_modes(part: Part, heldout: str = 'saved') -> Tuple[str, ...]:
    """A part's modes (MODE_SPECS): 'own' (the part's own view, the held-out somata from the run's source) decides;
    beside, on a one-odor-left-out part the entries' view and, where a held-out reading is on the part, its other
    source ('reread' in a run on the saved parts, 'own_view' in a run on the re-read), and on a two-thirds draw of a
    re-read run the saved parts' own view."""
    other = 'reread' if heldout == 'saved' else 'own_view'
    if part.kind == 'leave_one_out':
        return ('own', 'entries') + ((other,) if part.group != MEGAMAT else ())
    if part.kind == 'two_thirds' and heldout == 'reread':
        return ('own', 'own_view')
    return ('own',)


def heldout_of(mode: str, heldout: str) -> str:
    """The held-out source of a mode in a run whose own source is `heldout`."""
    h = MODE_SPECS[mode][1]
    return heldout if h == 'run' else h


def _first_reading(group: str) -> str:
    return _megamat_reading('kc_soma') if group == MEGAMAT else LEAVE_OUT_GROUPS[group][0]


def part_list(src: Source, n_two_thirds: Optional[int] = None, groups: Optional[Sequence[str]] = None,
              two_thirds: bool = True) -> List[Part]:
    """The whole panels, every one-odor-left-out part of every group (of `groups`, default all), and the two-thirds
    draws (the first `n_two_thirds`, default all; none without `two_thirds`)."""
    out = [Part('whole', '', 'all', -1, ())]
    for g, readings in LEAVE_OUT_GROUPS.items():
        if groups is not None and g not in groups:
            continue
        for label, part in src.leave_one_out(_first_reading(g)):
            out.append(Part('leave_one_out', g, str(label), -1, tuple((r, tuple(part)) for r in readings)))
    if not two_thirds:
        return out
    draws = src.two_thirds()
    if n_two_thirds is not None:
        draws = draws[:int(n_two_thirds)]
    for i, d in enumerate(draws):
        assign = [(MEGAMAT, tuple(d[_megamat_reading('kc_soma')]))]
        assign += [(r, tuple(d[r])) for r in PANEL_READINGS.values() if r in d]
        out.append(Part('two_thirds', 'all', f'draw{i}', i, tuple(assign)))
    return out


# ---------------------------------------------------------------------------
# the values on a part

@dataclass
class Values:
    """Every value a class reads on one part.

    Attributes:
        mega: per half, per statistic ('stage', 'downstream', each stage), {(name, wiring): strength error}.
        panels: per held-out reading, {(name, wiring): strength error}.
        guard: per held-out reading on a re-read part, {(name, wiring): all-view error}, else None.
        parted: the readings on a part ('megamat' for the four stages).
    """
    mega: Dict[str, Dict[str, Dict[Tuple[str, str], float]]]
    panels: Dict[str, Dict[Tuple[str, str], float]]
    guard: Dict[str, Optional[Dict[Tuple[str, str], float]]]
    parted: Tuple[str, ...]


def _as_dict(s: pd.Series) -> Dict[Tuple[str, str], float]:
    return {(str(k[0]), str(k[1])): float(x) for k, x in s.items() if np.isfinite(x)}


def compute_values(src: Source, assign: Mapping[str, Tuple[str, ...]], mode: str = 'own',
                   heldout: str = 'saved') -> Values:
    """The values on a part: megamat's four stages against each half of E136's split by its own reading (the stage
    error and the downstream error the root mean square of their stages' errors), the held-out readings against all
    their flies, each on its part (or whole); `mode` the view ('own' or 'entries'); `heldout` where a held-out reading
    on its part is read: 'saved' (the saved parts, in `mode`'s view) or 'reread' (the re-read reading; a part it has
    not re-read reads as not saved). Megamat is never re-read, and a whole reading is always the saved parts' (as
    scored)."""
    if heldout not in HELDOUT_SOURCES:
        raise ValueError(f'{heldout=}')
    mo = tuple(assign[MEGAMAT]) if MEGAMAT in assign else None
    mega = {}
    for h in HALVES:
        per = {}
        for s in STAGES:
            r = _megamat_reading(s)
            per[s] = src.errors(r, mo if mo is not None else tuple(src.odors[r]), src.halves[s][h], mode)
        df = pd.DataFrame(per)
        st = {s: df[s] for s in STAGES}
        st['stage'] = np.sqrt((df[list(STAGES)] ** 2).mean(axis=1, skipna=False))
        st['downstream'] = np.sqrt((df[list(DOWNSTREAM)] ** 2).mean(axis=1, skipna=False))
        mega[h] = {k: _as_dict(x) for k, x in st.items()}
    panels, guard = {}, {}
    for r in PANEL_READINGS.values():
        od = tuple(assign[r]) if r in assign else tuple(src.odors[r])
        if heldout == 'reread' and r in assign:
            x = src.reread(r, od) if src.reread is not None else None
            panels[r] = _as_dict(x) if x is not None else {}
        else:
            panels[r] = _as_dict(src.errors(r, od, 'all', mode))
        g = src.guard(r, od) if (src.guard is not None and r in assign) else None
        guard[r] = _as_dict(g) if g is not None else None
    return Values(mega=mega, panels=panels, guard=guard, parted=tuple(assign))


# ---------------------------------------------------------------------------
# the comparisons and the ladder

def _e136():
    from experiments import E136_stage_population_fit as F
    return F


def _sd(x) -> float:
    x = np.asarray(list(x), dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def family_spread(vals: Mapping[Tuple[str, str], float], scored: float) -> Tuple[float, str]:
    """The SD over the family's eight wirings (E136's `_sd`), or the scored spread where the family lacks a wiring."""
    v = [vals.get((FAMILY, w)) for w in WIRINGS]
    if all(x is not None and np.isfinite(x) for x in v):
        return _sd(v), 'part'
    return (float(scored) if scored is not None else np.nan), 'scored'


def has(vals: Mapping[Tuple[str, str], float], name: str, wirings: Sequence[str]) -> bool:
    return all((name, w) in vals for w in wirings)


def compare(vals: Mapping[Tuple[str, str], float], arm: str, base: str, spread: float,
            wirings: Sequence[str]) -> dict:
    """E136's `compare` of `arm` against `base` on `wirings` (per-wiring changes, se the larger of half the spread and
    the SD of the changes over sqrt(n), 'improves' below -IMPROVE_SE se, 'worse_than_spread' above the spread), with
    'better' (below -spread, E143's) beside."""
    F = _e136()
    a = {w: vals[(arm, w)] for w in wirings if (arm, w) in vals}
    b = {w: vals[(base, w)] for w in wirings if (base, w) in vals}
    c = F.compare(a, b, spread, list(wirings))
    if c.get('complete'):
        c['better'] = bool(np.isfinite(spread) and c['change'] < -spread)
        c['bar'] = float(F.IMPROVE_SE * c['se'])
    return c


def _scored_cmp(scored: Mapping) -> dict:
    c = dict(scored or {})
    c['source'] = 'scored'
    if c.get('complete') and 'se' in c:
        c.setdefault('better', bool(np.isfinite(c.get('spread', np.nan)) and c['change'] < -c['spread']))
        c['bar'] = float(_e136().IMPROVE_SE * float(c['se']))
    return c


def _read_cmp(vals, arm: str, base: str, scored: Mapping, wirings: Sequence[str], parted: bool,
              spread_vals=None) -> Optional[dict]:
    """A comparison on the part where both models are saved there; the scored one where the reading is whole and a
    model is not saved; None (not read) where the reading is on a part and a model is not saved."""
    if has(vals, arm, wirings) and has(vals, base, wirings):
        spread, src = family_spread(vals if spread_vals is None else spread_vals, (scored or {}).get('spread'))
        c = compare(vals, arm, base, spread, wirings)
        c['source'] = 'part' if parted else 'whole'
        c['spread_source'] = src if parted else ('whole' if src == 'part' else 'scored')
        return c
    if parted:
        return None
    return _scored_cmp(scored)


def reclass_on(cr: ClassRecord, v: Values) -> dict:
    """One class read again on a part (E136's `classify` ladder, as E142's and E143's `reclass`): the comparisons on the
    part (`_read_cmp`), the guard kept as scored except at a held-out panel re-read on the part, the fixed reasons kept
    and the permuted control's test made again with its fall as scored. Returns cls ('not read' where a reading on a
    part lacks the class's saved parts), the comparisons by statistic, the lists of the ladder, E141's and E136's added
    classes, and the marks."""
    rec = cr.rec
    marks: List[str] = []
    if 'megamat' not in rec:      # reads stopped or missing as scored: no class whatever the odors
        return dict(cls=cr.cls_scored, comps={}, marks=['kept as scored: no megamat reads'], extras={},
                    reasons=list(rec.get('reasons') or []), stage_worse=[], guard_worse=[], panel_worse=[],
                    panel_missing=[])
    mega_parted = MEGAMAT in v.parted
    M, Mb = v.mega[cr.half], v.mega[SPREAD_HALF]
    comps: Dict[str, Optional[dict]] = {}
    m = _read_cmp(M['stage'], cr.name, FAMILY, rec['megamat'], cr.wirings, mega_parted, Mb['stage'])
    st = {s: _read_cmp(M[s], cr.name, FAMILY, rec['stages'].get(s, {}), cr.wirings, mega_parted, Mb[s])
          for s in rec.get('stages', {})}
    if m is None or any(c is None for c in st.values()):
        return dict(cls=NOT_READ, comps={}, marks=['megamat parts not saved'], extras={}, reasons=[], stage_worse=[],
                    guard_worse=[], panel_worse=[], panel_missing=[])
    if m.get('source') == 'scored':
        marks.append('megamat kept as scored (parts not saved)')
    comps['megamat'] = m
    comps.update({f'stage/{s}': c for s, c in st.items()})
    pn = {}
    for k, sc in (rec.get('panels') or {}).items():
        r = HOLDS_PANELS.get(k)
        if r is None:
            continue
        c = _read_cmp(v.panels[r], cr.panel_name, FAMILY, sc, cr.wirings, r in v.parted)
        if c is None:
            return dict(cls=NOT_READ, comps=comps, marks=marks + [f'{r} parts not saved'], extras={}, reasons=[],
                        stage_worse=[], guard_worse=[], panel_worse=[], panel_missing=[])
        if c.get('source') == 'scored':
            marks.append(f'{r} kept as scored (parts not saved)')
        pn[k] = c
        comps[f'panel/{k}'] = c
    for k, sc in (rec.get('panels_beside') or {}).items():
        r = BESIDE_PANELS.get(k)
        if r is None:
            continue
        c = _read_cmp(v.panels[r], cr.panel_name, FAMILY, sc, cr.wirings, r in v.parted)
        if c is not None:
            comps[f'beside/{k}'] = c
    # rule 3's guard: kept as scored at megamat's stages (breadth not re-read there); at a held-out panel recomputed
    # where the part is re-read
    gd = rec.get('guard') or {}
    guard_worse = [s for s in (rec.get('guard_worse') or []) if s in STAGES]
    if any(s in gd for s in STAGES):
        marks.append('guard at the stages kept as scored')
    g_panel_worse = []
    for k, r in HOLDS_PANELS.items():
        gs = gd.get(k)
        if gs is None:
            continue
        gv = v.guard.get(r)
        if r in v.parted and gv is not None and has(gv, cr.panel_name, cr.wirings) and has(gv, FAMILY, cr.wirings):
            c = _read_cmp(gv, cr.panel_name, FAMILY, gs, cr.wirings, True)
            comps[f'guard/{k}'] = c
            worse = bool(c.get('complete') and c.get('worse_than_spread'))
        else:
            worse = bool(gs.get('complete') and gs.get('worse_than_spread'))
            if r in v.parted:
                marks.append(f'guard at {r} kept as scored')
        if worse:
            g_panel_worse.append(k)
    reasons = [r for r in (rec.get('reasons') or []) if not str(r).startswith(REASONS_RECOMPUTED)]
    if reasons:
        marks.append('fixed reasons kept')
    if not m.get('complete') or not all(c.get('complete') for c in st.values()):
        reasons.append('reads missing')
    fall = -float(m['change']) if m.get('complete') else np.nan
    cf = rec.get('control_fall')
    if cf is not None and np.isfinite(cf) and np.isfinite(fall) and not fall > cf:
        reasons.append('no better than the permuted control')
    stage_worse = [s for s, c in st.items() if c.get('worse_than_spread')]
    panel_worse = [k for k, c in pn.items() if c.get('complete') and c.get('worse_than_spread')]
    panel_worse += [k for k in g_panel_worse if k not in panel_worse]
    panel_missing = [k for k, c in pn.items() if not c.get('complete')]
    improves = bool(m.get('improves')) and not stage_worse and not guard_worse
    if reasons:
        cls = 'no class'
    elif improves and not panel_worse and not panel_missing:
        cls = 'holds'
    elif improves and panel_worse:
        cls = 'megamat only'
    elif improves:
        cls = 'improves (held-out panels not all read)'
    elif m.get('improves') and stage_worse:
        cls = "one stage at another's cost"
    elif m.get('improves') and guard_worse:
        cls = "strength at another view's cost"
    else:
        cls = 'does not improve'
    extras = added_classes(cr, v, cls, comps)
    return dict(cls=cls, comps=comps, marks=marks, extras=extras, reasons=reasons, stage_worse=stage_worse,
                guard_worse=guard_worse, panel_worse=panel_worse, panel_missing=panel_missing, fall=fall)


def added_classes(cr: ClassRecord, v: Values, cls: str, comps: Dict[str, dict]) -> Dict[str, Optional[bool]]:
    """E141's comparisons with A1 (into `comps` as 'vs_a1/...') and its added classes, "stands in for the rise" (a form
    that holds) and "does more than A1" (a dose that holds and improves on A1's megamat stage error, or is better on a
    held-out panel by more than the family's spread with none worse); E136's "adds" beside A0 ('adds/...'): the arm's
    megamat stage error (and A1's error after the PN dendrites) improves on A0's."""
    rec, out = cr.rec, {}
    mega_parted = MEGAMAT in v.parted
    M, Mb = v.mega[cr.half], v.mega[SPREAD_HALF]
    vs = cr.extra.get('against_a1')
    if vs:
        if vs.get('megamat'):
            c = _read_cmp(M['stage'], cr.name, A1, vs['megamat'], cr.wirings, mega_parted, Mb['stage'])
            if c is not None:
                comps['vs_a1/megamat'] = c
        for k, sc in (vs.get('panels') or {}).items():
            r = HOLDS_PANELS.get(k)
            if r is None:
                continue
            c = _read_cmp(v.panels[r], cr.panel_name, A1, sc, cr.wirings, r in v.parted, v.panels[r])
            if c is not None:
                comps[f'vs_a1/panel/{k}'] = c
    holds = cls == 'holds'
    if cr.extra.get('stands_in') is not None:
        out['stands_in'] = holds
    if cr.extra.get('does_more_than_a1') is not None:
        pn = [c for k, c in comps.items() if k.startswith('vs_a1/panel/') and c.get('complete')]
        mm = comps.get('vs_a1/megamat') or {}
        better = any(c.get('better') for c in pn)
        worse = any(c.get('worse_than_spread') for c in pn)
        out['does_more_than_a1'] = bool(holds and (bool(mm.get('improves')) or (better and not worse)))
    if 'adds_vs_A0' in rec:
        ad = _read_cmp(M['stage'], cr.name, A0, rec['adds_vs_A0'], cr.wirings, mega_parted, Mb['stage'])
        adds = None
        if ad is not None:
            comps['adds/stage'] = ad
            adds = bool(ad.get('improves'))
            if 'adds_downstream' in rec:
                dn = _read_cmp(M['downstream'], cr.name, A0, rec['adds_downstream'], cr.wirings, mega_parted,
                               Mb['downstream'])
                if dn is not None:
                    comps['adds/downstream'] = dn
                    adds = adds and bool(dn.get('improves'))
                else:
                    adds = None
        out['adds'] = adds
    return out


def scored_comparison(cr: ClassRecord, what: str) -> dict:
    """A comparison as scored in the class table ({} if absent)."""
    rec = cr.rec
    kind, _, key = what.partition('/')
    try:
        if what == 'megamat':
            return rec['megamat']
        if kind == 'stage':
            return rec['stages'][key]
        if kind == 'panel':
            return rec['panels'][key]
        if kind == 'beside':
            return rec['panels_beside'][key]
        if kind == 'guard':
            return rec['guard'][key]
        if kind == 'adds':
            return rec['adds_vs_A0'] if key == 'stage' else rec['adds_downstream']
        if kind == 'vs_a1':
            sub, _, k = key.partition('/')
            a = cr.extra['against_a1']
            return a['megamat'] if sub == 'megamat' else a['panels'][k]
    except (KeyError, TypeError):
        pass
    return {}


def flag_of(what: str) -> str:
    """The flag a comparison's class reads: megamat's fall and the "adds" / A1 megamat comparisons beyond the bar
    ('improves'); a stage, a panel or the guard beyond its spread ('worse_than_spread')."""
    if what in ('megamat', 'vs_a1/megamat') or what.startswith('adds/'):
        return 'improves'
    return 'worse_than_spread'


# ---------------------------------------------------------------------------
# the run

def _key(*parts) -> str:
    s = '__'.join(str(p) for p in parts if str(p) != '')
    return ''.join(ch if (ch.isascii() and (ch.isalnum() or ch in '_-.+|:/')) else '_' for ch in s)


def _heldout_label(part: Part, mode: str, heldout: str) -> str:
    """Where a row's held-out readings on a part were read ('none on a part' where every held-out reading is whole,
    as scored from the saved parts)."""
    on = [r for r in part.assignment if r != MEGAMAT]
    if not on:
        return 'none on a part'
    h = heldout_of(mode, heldout)
    return 'saved parts, entries' if (h == 'saved' and MODE_SPECS[mode][0] == 'entries') else SOURCE_LABELS[h]


def class_row(cr: ClassRecord, part: Part, mode: str, res: Mapping, heldout: str = 'saved') -> dict:
    ex = res.get('extras') or {}
    scored_ex = {'stands_in': cr.extra.get('stands_in'), 'does_more_than_a1': cr.extra.get('does_more_than_a1'),
                 'adds': cr.rec.get('adds')}
    row = dict(key=_key(cr.key, part.kind, part.group, part.label, mode), table=cr.table, arm=cr.arm, name=cr.name,
               kind=part.kind, group=part.group, label=part.label, draw=part.draw, mode=mode,
               heldout_source=_heldout_label(part, mode, heldout),
               cls_scored=cr.cls_scored, cls=res['cls'], read=res['cls'] != NOT_READ,
               same=res['cls'] == cr.cls_scored, fall=res.get('fall', np.nan),
               reasons='; '.join(map(str, res.get('reasons') or [])),
               stage_worse='; '.join(res.get('stage_worse') or []), guard_worse='; '.join(res.get('guard_worse') or []),
               panel_worse='; '.join(res.get('panel_worse') or []),
               marks='; '.join(dict.fromkeys(res.get('marks') or [])))
    for k in ('stands_in', 'does_more_than_a1', 'adds'):
        if k in ex:
            row[k] = ex[k]
            row[f'{k}_scored'] = scored_ex[k]
    return row


def _reading_of(what: str) -> str:
    """The reading a comparison is read at: a held-out reading (PANEL_READINGS) or 'megamat'."""
    for k, r in PANEL_READINGS.items():
        if what.endswith(k):
            return r
    return MEGAMAT


def comparison_rows(cr: ClassRecord, part: Part, mode: str, res: Mapping, heldout: str = 'saved') -> List[dict]:
    rows = []
    for what, c in (res.get('comps') or {}).items():
        if not c or not c.get('complete'):
            continue
        sc = scored_comparison(cr, what)
        flag = flag_of(what)
        rd = _reading_of(what)
        if rd == MEGAMAT:
            rsrc = 'saved parts (megamat)'
        elif what.startswith('guard/') and c.get('source') == 'part':
            rsrc = 're-read on the part (all views)'
        elif rd in part.assignment:
            rsrc = _heldout_label(part, mode, heldout)
        else:
            rsrc = 'whole (saved parts)'
        rows.append(dict(key=_key(cr.key, part.kind, part.group, part.label, mode, what), table=cr.table, arm=cr.arm,
                         kind=part.kind, group=part.group, label=part.label, draw=part.draw, mode=mode, statistic=what,
                         reading=rd, reading_source=rsrc,
                         source=c.get('source'), spread_source=c.get('spread_source', c.get('source')),
                         arm_value=c.get('arm'), ref=c.get('ref'), change=c.get('change'), se=c.get('se'),
                         spread=c.get('spread'), bar=c.get('bar'), improves=c.get('improves'),
                         worse_than_spread=c.get('worse_than_spread'), better=c.get('better'), flag=flag,
                         flag_value=bool(c.get(flag)),
                         scored_arm=sc.get('arm'), scored_ref=sc.get('ref'), scored_change=sc.get('change'),
                         scored_spread=sc.get('spread'), scored_flag=sc.get(flag)))
    return rows


def run(src: Source, tables: Mapping[str, dict], n_two_thirds: Optional[int] = None,
        log: Optional[Callable[[str], None]] = None, groups: Optional[Sequence[str]] = None,
        two_thirds: bool = True, heldout: str = 'saved') -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Every class on every part (`part_list`) in each of the part's modes (`part_modes`, the held-out somata on a
    part from `heldout`): (classes, comparisons)."""
    records = class_records(tables)
    parts = part_list(src, n_two_thirds, groups, two_thirds)
    krows, crows = [], []
    t0 = time.time()
    for i, part in enumerate(parts):
        for mode in part_modes(part, heldout):
            h = heldout_of(mode, heldout)
            if h == 'reread' and src.reread is None:
                continue
            v = compute_values(src, part.assignment, MODE_SPECS[mode][0], h)
            for cr in records:
                res = reclass_on(cr, v)
                krows.append(class_row(cr, part, mode, res, heldout))
                crows += comparison_rows(cr, part, mode, res, heldout)
        if log is not None and (i % 25 == 0 or i == len(parts) - 1):
            log(f'E152 part B: part {i + 1} of {len(parts)} ({part.kind} {part.group} {part.label}), '
                f'{time.time() - t0:.0f} s')
    return pd.DataFrame(krows), pd.DataFrame(crows)


# ---------------------------------------------------------------------------
# the classes through the odors

def identity(classes: pd.DataFrame, comps: pd.DataFrame, tol: float = IDENTITY_TOL) -> pd.DataFrame:
    """Per class, the whole panels read again against the class table: the class (and E141's and E136's added classes)
    as scored, and every comparison's arm, reference, change and spread within `tol` of the scored ones (those read
    from the saved parts; a comparison kept as scored is the scored one)."""
    w = classes[classes.kind == 'whole']
    cw = comps[(comps.kind == 'whole') & (comps.source != 'scored')] if len(comps) else comps
    rows = []
    for r in w.itertuples():
        c = cw[(cw.table == r.table) & (cw.arm == r.arm)] if len(cw) else cw
        diffs = []
        bad = []
        for x in c.itertuples():
            for a, b in (('arm_value', 'scored_arm'), ('ref', 'scored_ref'), ('change', 'scored_change'),
                         ('spread', 'scored_spread')):
                va, vb = getattr(x, a), getattr(x, b)
                if vb is None or (isinstance(vb, float) and not np.isfinite(vb)):
                    continue
                d = abs(float(va) - float(vb)) if np.isfinite(va) and np.isfinite(vb) else np.inf
                diffs.append(d)
                if d > tol:
                    bad.append(f'{x.statistic}:{a}')
        extras_same = all(getattr(r, k) == getattr(r, f'{k}_scored') for k in ('stands_in', 'does_more_than_a1', 'adds')
                          if hasattr(r, k) and isinstance(getattr(r, k), (bool, np.bool_)))
        ok = bool(r.same and not bad and extras_same)
        rows.append(dict(key=_key(f'{r.table}_{r.arm}'), table=r.table, arm=r.arm, name=r.name, cls_scored=r.cls_scored,
                         cls_whole=r.cls, same_class=bool(r.same), extras_same=bool(extras_same),
                         n_values=len(diffs), max_abs_diff=float(max(diffs)) if diffs else np.nan,
                         differ='; '.join(bad[:20]), identity=ok, marks=r.marks))
    return pd.DataFrame(rows)


def _shares(x: pd.Series) -> Dict[str, float]:
    return {str(k): float(v) for k, v in x.value_counts(normalize=True).sort_index().items()} if len(x) else {}


def class_summary(classes: pd.DataFrame, ident: pd.DataFrame) -> pd.DataFrame:
    """Per class: "stands through the odors" (the class as scored on every one-odor-left-out part, in the part's own
    view; None where a part is not read and none turns), the leads (each part on which it turns, with the class there),
    the parts not read, the entries' view beside, and its share of the two-thirds draws (over the draws read, in the
    deciding reading only, mode 'own'; the other source's share beside) with the shares of every class."""
    rows = []
    idm = ident.set_index(['table', 'arm'])
    for (table, arm), g in classes.groupby(['table', 'arm'], sort=False):
        loo = g[(g.kind == 'leave_one_out') & (g['mode'] == 'own')]
        loo_e = g[(g.kind == 'leave_one_out') & (g['mode'] == 'entries')]
        loo_r = g[(g.kind == 'leave_one_out') & g['mode'].isin(['reread', 'own_view'])]
        tr = loo_r[loo_r.read & ~loo_r.same]
        # the two-thirds draws in the deciding reading only (mode 'own': the re-read where the check missed); each draw
        # is also read on the other source (mode 'own_view'), beside, never pooled with it
        tt = g[(g.kind == 'two_thirds') & (g['mode'] == 'own') & g.read]
        tt_o = g[(g.kind == 'two_thirds') & g['mode'].isin(['reread', 'own_view']) & g.read]
        idok = bool(idm.loc[(table, arm), 'identity']) if (table, arm) in idm.index else False
        read = loo[loo.read]
        turns = read[~read.same]
        unread = loo[~loo.read]
        if not idok:
            stands = None
        elif len(turns):
            stands = False
        elif len(unread):
            stands = None
        else:
            stands = True
        te = loo_e[loo_e.read & ~loo_e.same]
        kept = bool(g['marks'].astype(str).str.contains('kept as scored: no megamat reads').all())
        if kept:
            stands = None
        rows.append(dict(
            key=_key(f'{table}_{arm}'), table=table, arm=arm, name=g['name'].iloc[0],
            cls_scored=g['cls_scored'].iloc[0],
            identity=idok, n_leave_one_out=int(len(loo)), n_read=int(len(read)), n_turns=int(len(turns)),
            n_not_read=int(len(unread)), stands=stands,
            verdict=('kept as scored (no megamat reads as scored)' if kept else 'no class: identity fails' if not idok
                     else 'stands through the odors' if stands else 'turns with an odor' if stands is False
                     else 'stands on the parts read'),
            turns_with='; '.join(f'{r.group}:{r.label} -> {r.cls}' for r in turns.itertuples()),
            not_read_groups='; '.join(sorted(set(unread['group']))),
            stands_entries_view=(None if not idok else not len(te) if len(loo_e[loo_e.read]) else None),
            turns_with_entries_view='; '.join(f'{r.group}:{r.label} -> {r.cls}' for r in te.itertuples()),
            heldout_source='; '.join(sorted(set(loo[loo.heldout_source != 'none on a part']['heldout_source'])))
            if len(loo) else '',
            other_source=('; '.join(sorted(set(loo_r['heldout_source']))) if len(loo_r) else ''),
            n_other_source_read=int(loo_r.read.sum()) if len(loo_r) else 0,
            stands_other_source=(None if not idok or not len(loo_r) or not loo_r.read.any() else not len(tr)),
            turns_with_other_source='; '.join(f'{r.group}:{r.label} -> {r.cls}' for r in tr.itertuples()),
            n_two_thirds_read=int(len(tt)),
            share_two_thirds=float(tt.same.mean()) if len(tt) else np.nan,
            shares_two_thirds=json.dumps(_shares(tt['cls'])),
            n_two_thirds_other_source_read=int(len(tt_o)),
            share_two_thirds_other_source=float(tt_o.same.mean()) if len(tt_o) else np.nan,
            marks='; '.join(dict.fromkeys(m for s in g['marks'] for m in str(s).split('; ') if m))))
    return pd.DataFrame(rows)


def statistic_summary(comps: pd.DataFrame) -> pd.DataFrame:
    """Per class and comparison: its change as scored, its sign and its flag (beyond the bar or the spread) on every
    one-odor-left-out part (the part's own view) and their shares on the two-thirds draws (part A's "stands through the
    odors" adds the halves; here the two-thirds draws are beside)."""
    rows = []
    if not len(comps):
        return pd.DataFrame()
    c = comps[comps['mode'] == 'own']
    for (table, arm, what), g in c.groupby(['table', 'arm', 'statistic'], sort=False):
        w = g[g.kind == 'whole']
        sc = float(w['scored_change'].iloc[0]) if len(w) and w['scored_change'].notna().any() else np.nan
        sf = w['scored_flag'].iloc[0] if len(w) else None
        sign = np.sign(sc) if np.isfinite(sc) else np.nan
        loo, tt = g[g.kind == 'leave_one_out'], g[g.kind == 'two_thirds']
        same_sign = (np.sign(loo['change'].astype(float)) == sign) if len(loo) else pd.Series(dtype=bool)
        tt_sign = (np.sign(tt['change'].astype(float)) == sign) if len(tt) else pd.Series(dtype=bool)
        lead = loo[~same_sign] if len(loo) else loo
        flag_same = (loo['flag_value'] == bool(sf)) if len(loo) and sf is not None else pd.Series(dtype=bool)
        rows.append(dict(
            key=_key(f'{table}_{arm}', what), table=table, arm=arm, statistic=what, flag=g['flag'].iloc[0],
            scored_change=sc, scored_flag=sf, whole_change=float(w['change'].iloc[0]) if len(w) else np.nan,
            n_leave_one_out=int(len(loo)),
            sign_every_leave_one_out=bool(np.isfinite(sign) and len(loo) and same_sign.all()),
            loo_change_min=float(loo['change'].min()) if len(loo) else np.nan,
            loo_change_max=float(loo['change'].max()) if len(loo) else np.nan,
            flag_every_leave_one_out=bool(len(flag_same) and flag_same.all()),
            sign_turns_with='; '.join(f'{r.group}:{r.label}' for r in lead.itertuples()),
            flag_turns_with='; '.join(f'{r.group}:{r.label}' for r in loo[~flag_same].itertuples())
            if len(flag_same) else '',
            n_two_thirds=int(len(tt)), share_two_thirds_sign=float(tt_sign.mean()) if len(tt) else np.nan,
            share_two_thirds_flag=(float((tt['flag_value'] == bool(sf)).mean()) if len(tt) and sf is not None
                                   else np.nan),
            share_two_thirds_beyond=float(tt['flag_value'].mean()) if len(tt) else np.nan,
            spread_on_part=bool((g[g.kind != 'whole']['spread_source'] == 'part').all()) if (g.kind != 'whole').any()
            else None))
    return pd.DataFrame(rows)


def outcome_h(summary: pd.DataFrame) -> dict:
    """Outcome (h): a class scored 'holds' (its identity passing) turns with one odor left out. Returns its reading
    ('holds', 'does not hold', 'does not hold on the parts read' where a 'holds' as scored is undecided and none turns,
    'no class' where no 'holds' as scored passes its identity), whether it holds, the classes scored 'holds' with
    their verdicts, and those that turn with their leads."""
    allh = summary[summary.cls_scored == 'holds']
    x = allh[allh.identity]
    turned = x[x.stands == False]       # noqa: E712 (a None stays out)
    undecided = x[x.stands.isna()]
    if len(turned):
        reading = 'holds'
    elif not len(x):
        reading = 'no class'
    elif len(undecided):
        reading = 'does not hold on the parts read'
    else:
        reading = 'does not hold'
    return dict(reading=reading, holds=reading == 'holds', holds_scored=list(allh['key']),
                identity_fails=list(allh.loc[~allh.identity, 'key']),
                turned={r.key: r.turns_with for r in turned.itertuples()},
                verdicts={r.key: r.verdict for r in allh.itertuples()})


# ---------------------------------------------------------------------------
# outputs

def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _write(df: pd.DataFrame, path: Path) -> Path:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    if path.suffix == '.parquet':
        df.to_parquet(tmp, index=False)
    else:
        df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write_json(path: Path, obj) -> Path:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=_jsonable) + '\n')
    os.replace(tmp, path)
    return path


def _jsonable(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return str(x)


OUTPUTS: Dict[str, str] = dict(identity='part_b_identity.csv', classes='part_b_classes.csv',
                               statistics='part_b_statistics.csv', summary='part_b_summary.csv',
                               summary_json='part_b_summary.json', comparisons='part_b_comparisons.parquet',
                               provenance='provenance_part_b.json')


def required_heldout(out: Optional[Path] = None) -> Optional[str]:
    """The held-out source the lock's rule asks for (REREAD_RULES 'check'): 'saved' where step 0's re-read check
    passed, 'reread' where it missed (the held-out somata re-read on every draw), None before step 0 (step0.json in
    `out`, default results/E152_odor_sampling/)."""
    p = (P.results_dir() if out is None else Path(out)) / 'step0.json'
    if not p.exists():
        return None
    rc = json.loads(p.read_text()).get('reread_check') or {}
    return 'saved' if rc.get('passed', True) else 'reread'


def part_b(lock: Optional[Mapping] = None, src: Optional[Source] = None, tables: Optional[Mapping[str, dict]] = None,
           out: Optional[Path] = None, n_two_thirds: Optional[int] = None, verbose: bool = True,
           groups: Optional[Sequence[str]] = None, two_thirds: bool = True, heldout: Optional[str] = None) -> dict:
    """Part B on the committed lock (disco's `require_lock`; refuses before it): every class on every part, the
    identity, the summaries and outcome (h), written to `out` (default disco's `results_dir()`). `heldout` is where the
    held-out somata on a part are read (HELDOUT_SOURCES; default the lock's rule, `required_heldout`, else 'saved'). A
    run is final when it is complete (every group, every two-thirds draw, no reading unsaved, no class not read for
    want of a re-read) and reads the held-out somata from the source the lock's rule asks for; a partial run (only some
    LEAVE_OUT_GROUPS, or no two-thirds draws) writes its files with the suffix '_partial', any other non-final run with
    '_provisional_<source>', and neither is what `score_part_b` returns. Returns the summary (score_part_b's dict)."""
    lock = P.require_lock() if lock is None else lock
    tables = load_tables() if tables is None else tables
    info = dict(errors='given', missing=[])
    if src is None:
        src, info = default_source(tables, log=(lambda s: print(s, flush=True)) if verbose else None)
    out = P.results_dir() if out is None else Path(out)
    t0 = time.time()
    required = required_heldout(out)
    heldout = (required or 'saved') if heldout is None else heldout
    if heldout not in HELDOUT_SOURCES:
        raise ValueError(f'{heldout=}')
    partial = (groups is not None and set(groups) != set(LEAVE_OUT_GROUPS)) or not two_thirds \
        or n_two_thirds is not None
    classes, comps = run(src, tables, n_two_thirds, log=(lambda s: print(s, flush=True)) if verbose else None,
                         groups=groups, two_thirds=two_thirds, heldout=heldout)
    own = classes[classes['mode'] == 'own'] if len(classes) else classes
    pat = '|'.join(f'{r} parts not saved' for r in PANEL_READINGS.values())
    unread_reread = int(((own['heldout_source'] == SOURCE_LABELS['reread']) & ~own['read'] &
                         own['marks'].astype(str).str.contains(pat, regex=True)).sum()) if len(own) else 0
    final = bool(not partial and not info['missing'] and required is not None and heldout == required
                 and not unread_reread)
    why = [w for w, c in (('partial', partial), ('readings not saved', bool(info['missing'])),
                          ('no step 0', required is None),
                          (f'held-out source {heldout}, the lock asks {required}', required is not None and
                           heldout != required),
                          (f'{unread_reread} classes on parts not re-read', bool(unread_reread))) if c]
    ident = identity(classes, comps)
    summ = class_summary(classes, ident)
    stats = statistic_summary(comps)
    h = outcome_h(summ)
    sfx = '' if final else '_partial' if partial else f'_provisional_{heldout}'
    paths = {k: out / (v.replace('.', f'{sfx}.', 1) if sfx else v) for k, v in OUTPUTS.items()}
    _write(ident, paths['identity'])
    _write(classes, paths['classes'])
    _write(stats, paths['statistics'])
    _write(summ, paths['summary'])
    _write(comps, paths['comparisons'])
    res = dict(outcomes=['h'] if h['holds'] else [], outcome_h=h['reading'], h_holds=bool(h['holds']), h=h,
               outcome_text=(lock.get('outcomes') or {}).get('h'),
               classes={r.key: dict(table=r.table, arm=r.arm, cls_scored=r.cls_scored, verdict=r.verdict,
                                    stands=r.stands, turns_with=r.turns_with, not_read=r.not_read_groups,
                                    share_two_thirds=r.share_two_thirds,
                                    shares_two_thirds=json.loads(r.shares_two_thirds),
                                    stands_entries_view=r.stands_entries_view,
                                    heldout_source=r.heldout_source, other_source=r.other_source,
                                    stands_other_source=r.stands_other_source,
                                    turns_with_other_source=r.turns_with_other_source)
                        for r in summ.itertuples()},
               identity=dict(n=int(len(ident)), passed=int(ident['identity'].sum()) if len(ident) else 0,
                             failed=list(ident.loc[~ident['identity'], 'key']) if len(ident) else [],
                             max_abs_diff=float(ident['max_abs_diff'].max()) if len(ident) else np.nan),
               n_parts=dict(leave_one_out=int(classes.loc[classes.kind == 'leave_one_out', 'label'].groupby(
                   classes['group']).nunique().sum()) if len(classes) else 0,
                   two_thirds=int(classes.loc[classes.kind == 'two_thirds', 'draw'].nunique()) if len(classes) else 0),
               tables={k: str(p) for k, p in paths.items() if k not in ('summary_json', 'provenance')},
               errors_source=info['errors'], not_saved=list(info['missing']), partial=bool(partial),
               final=final, not_final_because=why, heldout_source=heldout, heldout_required=required,
               reread_parts=info.get('reread_parts'),
               e149_megamat=info.get('e149_megamat'), guard=info.get('guard'), step0=step0_files(out),
               groups=list(groups or LEAVE_OUT_GROUPS), two_thirds=bool(two_thirds),
               guard_reread=src.guard is not None, choices=list(CHOICES),
               lock_sha256=lock.get('sha256'), time=_now(), host=_host())
    _write_json(paths['summary_json'], res)
    inputs = {}
    for t, _, _ in CLASS_TABLES:
        p = table_path(t)
        if p.exists():
            inputs[t] = dict(path=str(p), sha256=_sha256(p))
    _write_json(paths['provenance'], dict(part='part_b', script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                                          lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1),
                                          n_two_thirds=n_two_thirds, errors_source=info['errors'],
                                          not_saved=list(info['missing']), partial=bool(partial), final=final,
                                          not_final_because=why, heldout_source=heldout,
                                          heldout_required=required, reread_parts=info.get('reread_parts'),
                                          groups=list(groups or LEAVE_OUT_GROUPS), two_thirds=bool(two_thirds),
                                          guard_reread=src.guard is not None, e149_megamat=info.get('e149_megamat'),
                                          guard=info.get('guard'), step0=step0_files(out), class_tables=inputs,
                                          choices=list(CHOICES)))
    return res


def step0_files(out: Optional[Path] = None) -> List[str]:
    """disco's step 0 records written so far (step0*.json in `out`, default results/E152_odor_sampling/); part B's
    numbers are final only once step 0's identities are in."""
    try:
        return sorted(p.name for p in (P.results_dir() if out is None else Path(out)).glob('step0*.json'))
    except OSError:
        return []


def score_part_b(lock: Mapping) -> dict:
    """disco's score's call: part B's summary (part_b_summary.json) when it was computed on this lock as a full run,
    else part B run now. Returns a dict with 'outcomes' (['h'] when outcome (h) holds, else [], as viki's
    `score_part_c`), 'outcome_h' (its reading: 'holds', 'does not hold', 'does not hold on the parts read', 'no
    class'), the classes and the tables' paths."""
    p = P.results_dir() / OUTPUTS['summary_json']
    if p.exists():
        d = json.loads(p.read_text())
        if d.get('lock_sha256') == lock.get('sha256') and d.get('final'):
            return d
    return part_b(lock)


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('part_b', 'reread_b', 'reread_b_counts', 'reread_b_smoke'))
    ap.add_argument('--shard', default='0/1', help="--part reread_b: 'k/n', this shard of part B's re-read")
    ap.add_argument('--jobs', type=int, default=1, help='--part reread_b: processes')
    ap.add_argument('--n-two-thirds', type=int, default=None, help='only the first N two-thirds draws (a trial)')
    ap.add_argument('--groups', nargs='+', choices=list(LEAVE_OUT_GROUPS), default=None,
                    help='only these panels\' one-odor-left-out parts (a partial run, files *_partial)')
    ap.add_argument('--no-two-thirds', action='store_true', help='no two-thirds draws (a partial run)')
    ap.add_argument('--heldout', choices=HELDOUT_SOURCES, default=None,
                    help="the held-out somata on a part: the saved parts' own view or the re-read (default: the lock's "
                         'rule after step 0)')
    a = ap.parse_args(argv)
    if a.part != 'part_b':
        n = int(a.shard.split('/')[1]) if a.part == 'reread_b_counts' else None
        res = (part_reread_b(a.jobs, a.shard) if a.part == 'reread_b' else
               reread_b_counts(n) if a.part == 'reread_b_counts' else smoke_reread_b())
        print(json.dumps(res, indent=1, default=str))
        return
    res = part_b(n_two_thirds=a.n_two_thirds, groups=a.groups, two_thirds=not a.no_two_thirds, heldout=a.heldout)
    print(json.dumps(dict(outcomes=res['outcomes'], outcome_h=res['outcome_h'], identity=res['identity'],
                          h=res['h'], not_saved=res['not_saved'], partial=res['partial'], final=res['final'],
                          not_final_because=res['not_final_because'], heldout_source=res['heldout_source'],
                          e149_megamat=res['e149_megamat'], guard=res['guard'],
                          classes={k: (v['verdict'], v['turns_with']) for k, v in res['classes'].items()}),
                     indent=1, default=str))


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E151's part B score: the nine calyx settings at pn_inhadd 1000 with validation2's six ORN flies' own inputs (atlas's
part of validation2's reading of the calyx on its other flies and odors and with each ORN fly's own input;
experiment_priorities.md, E151; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 20:07;
atlas's part claimed 2026-11-28 20:24). The lock, part A and the score are disco's
(experiments/E151_validation2_other_flies.py), the reads hal's (experiments/E151_reads.py); E150's part B
(experiments/E150_input_flies.py) is the model this module follows and the code it reuses.

`score_part_b(lock)` (disco's `--part score` calls it beside part A's classes; no simulation) reads validation2's somata
against the six flies that every score uses (set k: E150's part-B reading 'kc_soma/validation2/on', E136's
`score_panels` reading of a held-out panel), strength by odor in one-fly units with the other views beside:
1. each of the nine (NINE: F, B, G, D1.8, K, N, A1, D5.8, S) as a population of model flies on T (validation2's six
   input flies times the four T wirings; F, K and A1 are E150's reads F1000, K1000 and A1, the six others E151's),
   beside its wirings' mean view at the lab's input on the same wirings (the settings' saved runs, E143's
   `setting_runs`), with "a fair stand-in" (E147's class, the spread as scored), the input-fly and wiring terms, a model
   fly against the others and the spread over model flies (E150's `population_record`); E150's missing-read and unheld
   rules;
2. the agreement of the two orders over the nine: Spearman ρ between the populations' strength errors and the wirings'
   mean views' strength errors, "the order stands through the input flies" at ρ >= 0.8 (outcome (h) when it does not),
   the two orders, and ρ on the other views beside;
3. the contrasts paired by model fly on T (E150's `paired_change`): each of the eight against F, the dose (D5.8 minus B;
   outcome (i) when it does not stand through the input flies) and D1.8 minus B, each with its scored counterpart
   (E150's `scored_difference` of the class tables' per-wiring changes); K minus F is also checked against E150's;
4. beside, classing nothing: every population and every wirings' mean view against sets i and j (disco's `set_reading`
   and `read_run_at_set`, each set's own reading on its own odors; a population read as its runs' mean views scored with
   the set's reference), the order of the nine at each set and its ρ with the order at the six; set k by its own reading
   too (the six setting the curve and the noise, the lock's judgment 2; the six as scored are E150's path, all 20 flies
   setting them), so that the three sets are read alike; skipped, and said so, while disco's functions are not
   implemented;
5. the checks: the six identity runs (step 6) against each setting's saved lab run on P3 (0 differing spike counts and
   responses, APL on and off); every read's input against E150's lock hashes of validation2's input frames; the identity
   of the path (`path_identity_rows`: the lab's input read here against the class tables, the experiments' own
   score_panels.csv, E150's part-A views and E150's part B); F, K and A1's populations and K minus F against E150's part B
   (outcome (j) when any identity fails);
6. realism per read (E150's `realism_rows`).
CHOICES lists the readings where the entry is silent (E150's part B's, unless stated).

Outputs (disco's `results_dir()`, only once a part-B read of E151 is saved): score_part_b_populations.csv,
score_part_b_model_flies.csv, score_part_b_order.csv, score_part_b_paired.csv, score_part_b_sets.csv,
score_part_b_realism.csv, score_part_b_identity.csv, score_part_b_identity_runs.csv and score_part_b_tables.md.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E151_part_b_score --part path_identity   # the lab's input only, no part-B read
    ./venv/bin/python -u -m experiments.E151_part_b_score --part score_b         # needs E151's committed lock
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E150_heldout_panels_calyx as D
from experiments import E150_input_flies as I
from experiments import E151_validation2_other_flies as P
from kcq import harness as H

MODULE = 'experiments/E151_part_b_score.py'
E136, E139, E141 = I.E136, I.E139, I.E141
READING = P.KEY                                   # 'kc_soma/validation2/on': validation2's somata against the six
INPUT = P.PART_B_INPUT                            # 'validation2'
SPREAD_KEY = I.spread_key(READING)                # 'validation2/validation2/on', E136's spread key
T_WIRINGS = tuple(P.T_WIRINGS)
# the nine at pn_inhadd 1000 by their part-B names, in the entry's table order (highest strength error as scored first)
NINE: Tuple[str, ...] = ('F', 'B', 'G', 'D1.8', 'K', 'N', 'A1', 'D5.8', 'S')
# each one's saved runs at the lab's input (E143's setting name, also E150's part-A name) and its record in a class table
LAB_SETTING: Dict[str, str] = {'F': 'E139:F_inhadd1000', 'B': 'E139:B_inhadd1000', 'K': 'E139:K_inhadd1000',
                               'A1': 'E136:A1', **{s: f'E141:{s}_inhadd1000' for s in ('D1.8', 'D5.8', 'N', 'G', 'S')}}
SCORED_RECORD: Dict[str, Tuple[str, str]] = {'F': (E139, 'F_inhadd1000'), 'B': (E139, 'B_inhadd1000'),
                                             'K': (E139, 'K_inhadd1000'), 'A1': (E136, 'A1'),
                                             **{s: (E141, f'{s}_inhadd1000') for s in ('D1.8', 'D5.8', 'N', 'G', 'S')}}
# the class tables (lock file name, path under results/<experiment>/) and the experiments' per-wiring panel scores
CLASS_FILES: Dict[str, Tuple[str, Tuple[str, ...]]] = {E136: ('e136_classes', ('measure_strength', 'classes.json')),
                                                       E139: ('e139_classes', ('classes.json',)),
                                                       E141: ('e141_classes', ('classes.json',))}
PANEL_FILES: Dict[str, Tuple[str, ...]] = {E136: ('measure_strength', 'score_panels.csv'),
                                           E139: ('score_panels.csv',), E141: ('score_panels.csv',)}
# F, K and A1 by their E150 names ('F' -> 'F1000'), from disco's NINE_PART_B
E150_NAME: Dict[str, str] = {k: v[1] for k, v in P.NINE_PART_B.items() if v[0] == D.EXPERIMENT}
# the contrasts paired by model fly: (name, a, b), a minus b
CONTRASTS: Tuple[Tuple[str, str, str], ...] = tuple((f'{x}_minus_F', x, 'F') for x in NINE if x != 'F') + (
    ('D5.8_minus_B', 'D5.8', 'B'), ('D1.8_minus_B', 'D1.8', 'B'))
DOSE = 'D5.8_minus_B'
ORDER_STANDS_RHO = P.ORDER_STANDS_RHO
ORDER_CLASSES: Tuple[str, str] = ('the order stands through the input flies', 'the order turns')
VIEWS: Tuple[str, ...] = tuple(v for v, _ in I.VIEW_COLUMNS)      # strength, sharing, breadth, all_views
# the sets read beside (disco's set_reading, each set by its own reading): i and j, and k read the same way
SETS_READ: Tuple[str, ...] = ('k', 'i', 'j')
IDENTITY_TOL = P.IDENTITY_TOL                     # the lock's identity_tol (1e-12; E150's part B used E147's 1e-9)
# folders in place of the defaults (tests): 'e150' (E150's results folder, for its part-A views and part-B tables)
DIRS: Dict[str, Path] = {}

CHOICES: Tuple[str, ...] = (
    "the nine and their model flies: F, K and A1 are E150's held reads F1000, K1000 and A1 on validation2 (E150's "
    "`reads_table` and run folders), the six others E151's (disco's `reads_table`, `run_dirs`); the lab's input is each "
    "setting's saved runs on T (E143's `setting_runs` of E136:A1, E139's F, B and K and E141's D1.8, D5.8, N, G and S at "
    "pn_inhadd 1000)",
    "every run is read at validation2's somata as E150's part B reads them (`read_panel_sides`: E136's `score_panels` "
    "reading of a held-out panel, against the six flies by E134's `fly_reference_for`, seed index the wiring's)",
    "the model flies of a population are its held reads (disco's `is_held`, E150's); unheld reads are left out and "
    "counted, more than a ninth unheld gives no class (E147's `unheld_rule`); a population missing any planned read "
    "(disco's `planned_points(7)` for the six, E150's `planned_tags` for F, K and A1) has no class",
    "a setting of the six whose identity run (step 6) fails, or is not saved, has no class (E150 withheld a class only "
    "for a failed identity run; here a missing one withholds it too, since step 6 comes first in every lane)",
    "a read whose input is not the lock's (E150's `check_inputs_b` rule: E150's committed lock hashes, the identity fly's "
    "zero-deviation input, else the saved <tag>_orn.parquet within E147's INPUT_ATOL) stays in its population, whose "
    "class is withheld, and counts under (j); where E151's lock holds input hashes of its own they must be E150's",
    "'a fair stand-in' with the spread as scored: E136's classes.json spread at validation2's somata (the SD of the "
    "family's eight wirings at the lab's input), its all-views spread beside; the terms, a model fly against the others "
    "and the model flies' class as E147's (E150's `population_record`)",
    "the order: Spearman ρ over the nine (scipy's average ranks for ties) on strength between the populations' errors and "
    "the wirings' mean views' errors at the lab's input on T; its class only when all nine populations have a class; ρ "
    "on sharing, breadth and all views beside, and ρ with the errors as scored (the class tables' mean over T of each "
    "wiring's error) beside; outcome (h) is the class 'the order turns'",
    "a contrast paired by model fly is E150's `paired_change` on T (a minus b on the same wiring and input fly), its "
    "counterpart as scored E150's `scored_difference` of the two class records' comparisons at validation2 (A1's in "
    "E136's table, F, B and K's in E139's, the others' in E141's); no class when either population has none; outcome "
    "(i) is D5.8 minus B not standing through the input flies",
    "the sets beside: disco's `set_reading(set)` (its own flies on its own odors, its own curve and noise) and "
    "`read_run_at_set` for every held read and every lab run; a population is its runs' mean views (kcq.population_fit's "
    "`mean_views`) scored with the set's reference (`score_views`), the wirings' mean view likewise; ρ of each set's "
    "order with the six's as scored; set k by its own reading beside (the lock's judgment 2), so that ρ of i and j with "
    "k read alike is given too; a set whose reading is not available is skipped, and said so",
    "the identity of the path, within the lock's identity_tol (1e-12): each wiring's strength error read here against its "
    "experiment's score_panels.csv (E136's measure_strength for A1, E139's for F, B and K, E141's for the others), the "
    "mean over T against the class record's 'arm', every view per wiring against E150's part-A views (errors.parquet, "
    "reading 'all'), and for F, K and A1 the wirings' mean views against E150's score_part_b_populations.csv; a setting "
    "whose path identity fails has no class",
    "outcome (j): an identity run that fails, a read whose input is not the lock's, a failed path identity, or F, K and "
    "A1's populations or K minus F read here differing from E150's part B; a missing identity run withholds a class but "
    "is not a failure",
    "realism per read: E150's `realism_rows` (the response rates beside the read's operating point, the threshold and "
    "the APL->KC scale against the setting's own lab run on the same wiring, the largest spike counts)",
)


# ---------------------------------------------------------------------------
# sources

def e150_dir() -> Path:
    """E150's results folder (its part-A views and part-B tables): DIRS['e150'] in tests."""
    return Path(DIRS['e150']) if 'e150' in DIRS else H.results_dir(D.EXPERIMENT)


def class_tables(lock: Optional[Mapping] = None) -> Dict[str, dict]:
    """The class tables of E136 (measure_strength), E139 and E141 ({experiment: its classes.json}), from the lock's files
    where it names them; a table that is not saved is left out."""
    out = {}
    for exp, (name, path) in CLASS_FILES.items():
        p = I._lock_file(lock, name, exp, path)
        if p.exists():
            out[exp] = json.loads(p.read_text())
    return out


def scored_records(tables: Mapping[str, dict]) -> Dict[str, Optional[dict]]:
    """Each of the nine's class record (SCORED_RECORD), None where its table or record is missing."""
    return {n: ((tables.get(exp) or {}).get('classes') or {}).get(arm) for n, (exp, arm) in SCORED_RECORD.items()}


def scored_comparisons(records: Mapping[str, Optional[dict]]) -> Dict[str, Optional[dict]]:
    """Each of the nine's comparison at validation2's somata as scored (E150's `scored_comparison`: the per-wiring
    changes against the family on T, their mean 'change', the setting's mean 'arm', the spread)."""
    return {n: I.scored_comparison(records.get(n), SPREAD_KEY) for n in NINE}


def spreads_as_scored(tables: Mapping[str, dict]) -> Tuple[float, float]:
    """E136's spread at validation2's somata on strength and on all views (classes.json 'spreads' and
    'beside.spreads_all_views')."""
    e136 = tables.get(E136) or {}
    guard = (e136.get('beside') or {}).get('spreads_all_views') or {}
    return float((e136.get('spreads') or {}).get(SPREAD_KEY, np.nan)), float(guard.get(SPREAD_KEY, np.nan))


def panel_scores() -> Dict[str, pd.DataFrame]:
    """Each experiment's score_panels.csv rows at validation2's somata ({experiment: rows}; missing files left out)."""
    out = {}
    for exp, path in PANEL_FILES.items():
        p = H.results_dir(exp).joinpath(*path)
        if p.exists():
            t = pd.read_csv(p)
            out[exp] = t[(t.input == INPUT) & (t.panel == INPUT) & (t.condition == 'on') & (t.stage == 'kc_soma')]
    return out


def part_a_errors(lock: Optional[Mapping] = None) -> Optional[pd.DataFrame]:
    """E150's part-A errors at validation2's somata against all six flies (views/errors.parquet, reading 'all'; the
    lock's 'e150_errors' file where it names it), or None where not saved."""
    e = ((lock or {}).get('files') or {}).get('e150_errors')
    p = D.resolve(e['path']) if e and 'e150' not in DIRS else e150_dir() / 'views' / 'errors.parquet'
    if not p.exists():
        return None
    e = pd.read_parquet(p)
    e = e[(e['key'].astype(str) == READING) & (e['reading'].astype(str) == 'all')]
    return e.assign(name=e['name'].astype(str), wiring=e['wiring'].astype(str))


def e150_table(name: str) -> Optional[pd.DataFrame]:
    """One of E150's part-B tables (score_part_b_<name>.csv), or None."""
    p = e150_dir() / f'score_part_b_{name}.csv'
    return pd.read_csv(p) if p.exists() else None


# ---------------------------------------------------------------------------
# the reads

POINT_COLUMNS: Tuple[str, ...] = ('tag', 'setting', 'source', 'src_setting', 'input', 'fly', 'wiring', 'step',
                                  'identity', 'held', 'group')


def points(rows: Optional[pd.DataFrame], rows_e150: Optional[pd.DataFrame]) -> pd.DataFrame:
    """The reads of the nine on validation2, the last row per tag: E151's (disco's `reads_table` rows whose tags parse;
    step 6 for the identity fly, 7 otherwise) and E150's of F1000, K1000 and A1 on validation2 (E150's `part_b_points`,
    not its identity fly), each with 'setting' the nine's name ('src_setting' the source's), 'source' ('E151' or
    'E150'), 'identity', 'held' (disco's `is_held`) and 'group' '<setting>/validation2'."""
    out = []
    if rows is not None and len(rows):
        for r in rows.drop_duplicates('tag', keep='last').to_dict('records'):
            try:
                s, inp, fly, w = P.parse_tag(str(r['tag']))
            except ValueError:
                continue
            ident = fly == P.IDENTITY_FLY
            out.append(dict(r, setting=s, source='E151', src_setting=s, input=inp, fly=fly, wiring=w,
                            step=6 if ident else 7, identity=ident, held=bool(P.is_held(r)), group=f'{s}/{inp}'))
    by_src = {v: k for k, v in E150_NAME.items()}
    e = I.part_b_points(rows_e150)
    for r in e.to_dict('records') if len(e) else []:
        if r['input'] != INPUT or r['setting'] not in by_src or r['identity']:
            continue
        name = by_src[r['setting']]
        out.append(dict(r, setting=name, source='E150', src_setting=r['setting'], group=f'{name}/{INPUT}'))
    return pd.DataFrame(out) if out else pd.DataFrame(columns=list(POINT_COLUMNS))


def run_dirs(r: Mapping) -> List[Path]:
    """A read's run folders: E150's `run_dirs` for E150's reads, disco's for E151's."""
    mod = D if r['source'] == 'E150' else P
    return mod.run_dirs(int(r['step']), r['src_setting'], r['input'], r['wiring'], r['fly'])


def available(pts: pd.DataFrame) -> pd.DataFrame:
    """The points whose run is saved (its <tag>_run.json locally or in the archive)."""
    if not len(pts):
        return pts
    keep = [any((Path(d) / f"{r['tag']}_run.json").exists() for d in run_dirs(r)) for r in pts.to_dict('records')]
    return pts[np.asarray(keep, dtype=bool)]


def load_point(r: Mapping):
    """A read's saved run (`kcq.stage_readings.SavedRun`, E134's step-3 layout in its run folders), or None."""
    from kcq import stage_readings as R
    try:
        return R.load_step3_run(str(r['tag']), dirs=run_dirs(r))
    except FileNotFoundError:
        return None


def planned_tags(setting: str) -> set:
    """The tags planned for one of the nine on validation2: disco's `planned_points(7)` for the six, E150's
    `planned_tags` for F, K and A1 (its step 6 for A1, step 7 for F1000 and K1000)."""
    if setting in E150_NAME:
        return set(I.planned_tags(E150_NAME[setting], INPUT))
    return {P.point_tag(p.setting, p.fly, p.wiring) for p in P.planned_points(7) if p.setting == setting}


def lab_runs(setting: str, wirings: Sequence[str] = T_WIRINGS) -> Tuple[Dict[str, tuple], Dict[str, dict]]:
    """One of the nine's saved runs at the lab's validation2 input on `wirings` (E143's `setting_runs` of
    LAB_SETTING; missing wirings left out) as model flies of the input fly 'lab' ({'lab_<setting>_validation2_<wiring>':
    (wiring, 'lab', run)}), and per wiring the run's own record (rates, largest counts, held parameters): E150's
    `lab_runs` for any of the nine."""
    from experiments import E143_megamat_fly_sampling as E143
    got = E143.setting_runs(E143.SETTING_BY_NAME[LAB_SETTING[setting]], INPUT, list(wirings))
    runs = {f'lab_{setting}_{INPUT}_{w}': (w, 'lab', got[w]) for w in wirings if w in got}
    return runs, {w: I._run_record(got[w]) for w in wirings if w in got}


def differing(run, ref) -> dict:
    """The entries whose spike counts and responses differ between two runs, APL on and off (-1 where the matrices'
    shapes or odors differ), and 'passed' (0 differing): E150's `identity_step5` comparison."""
    rec = {}
    for c in ('on', 'off'):
        for k in ('spike_counts', 'responses'):
            a = H.abbrev_columns(run.conditions[c][k].astype(float))
            b = H.abbrev_columns(ref.conditions[c][k].astype(float))
            same = a.shape == b.shape and set(a.columns) == set(b.columns)
            rec[f'differing_{k}_{c}'] = int((a.to_numpy() != b[list(a.columns)].to_numpy()).sum()) if same else -1
    rec['passed'] = bool(all(v == 0 for k, v in rec.items() if k.startswith('differing_')))
    return rec


def identity_run(pts: pd.DataFrame, setting: str, lab: Mapping[str, tuple]) -> dict:
    """Step 6 for one setting of the six: its identity read (IDENTITY_FLY on IDENTITY_WIRING) against the setting's
    saved lab run on that wiring (`lab`, `lab_runs`' runs); 'passed' None where either is not saved."""
    w = P.IDENTITY_WIRING
    g = pts[(pts.setting == setting) & pts.identity.astype(bool) & (pts.source == 'E151')] if len(pts) else pts
    ref = next((v[2] for v in lab.values() if v[0] == w), None)
    if not len(g):
        return dict(setting=setting, tag=P.point_tag(setting, P.IDENTITY_FLY, w), wiring=w, passed=None,
                    why='the identity run is not saved')
    r = g.iloc[-1].to_dict()
    run = load_point(r)
    if run is None or ref is None:
        return dict(setting=setting, tag=r['tag'], wiring=w, passed=None,
                    why='the identity run is not saved' if run is None else 'the lab run on its wiring is not saved')
    return dict(setting=setting, tag=r['tag'], wiring=w, **differing(run, ref))


def _lock_input_section(lock: Optional[Mapping]) -> Optional[dict]:
    """E151's lock's record of validation2's input frames in E150's format ({'validation2': {'inputs_sha256', ...}}),
    found as hal's runner finds it (E151_reads' `lock_input_section`): its part_b.input_flies (E150's section, or a
    mapping holding it under 'validation2'), else its top-level input_flies.validation2; None where neither is there."""
    b = (lock or {}).get('part_b') or {}
    for sec in (b.get('input_flies'), (lock or {}).get('input_flies')):
        if not isinstance(sec, Mapping) or not sec:
            continue
        if isinstance(sec.get(INPUT), Mapping):
            sec = sec[INPUT]
        if sec.get('inputs_sha256'):
            return {INPUT: dict(sec)}
    return None


def expected_inputs(lock: Optional[Mapping]) -> Tuple[Dict[Tuple[str, str], Optional[str]], dict]:
    """The input's sha256 each read should have, per (input, fly): E150's committed lock's hashes of validation2's input
    frames (each input fly's 'repro' input, the identity fly's zero-deviation input; E150's `expected_inputs`); and
    whether E151's lock, where it holds hashes of its own, has the same ones."""
    e150 = json.loads(D.LOCK_COPY.read_text()) if D.LOCK_COPY.exists() else {}
    want = {k: v for k, v in I.expected_inputs(e150).items() if k[0] == INPUT}
    own_sec = _lock_input_section(lock)
    own = {k: v for k, v in I.expected_inputs({'input_flies': own_sec}).items()} if own_sec else {}
    info = dict(source="E150's committed lock (experiments/E150_lock.json)" if want else 'none: computed from input_fly',
                n_hashes=len(want), e151_lock_hashes=len(own),
                e151_lock_agrees=None if not own else bool(all(want.get(k) == v for k, v in own.items())))
    return want, info


def check_inputs(pts: pd.DataFrame, want: Mapping[Tuple[str, str], Optional[str]]) -> Tuple[List[str], dict]:
    """E150's `check_inputs_b` on the nine's reads, with each read's own run folders: a read passes when its row's
    input_sha256 is `want`'s for its input fly (E150's `frame_sha256` of `input_fly` where `want` has none), or when its
    saved input (<tag>_orn.parquet) is within E147's INPUT_ATOL of `input_fly` entry by entry; a row whose
    'input_variant' is not its fly's ('zero' for the identity fly, 'repro' otherwise) is bad. Returns (bad tags,
    {'n_bitwise', 'n_within_atol', 'max_abs_diff'})."""
    from experiments import E147_megamat_input_flies as M
    want = dict(want)
    frames: Dict[Tuple[str, str], pd.DataFrame] = {}
    bad, n_bit, n_tol, worst = [], 0, 0, 0.0
    for r in pts.to_dict('records') if len(pts) else []:
        inp, fly = r['input'], r['fly']
        variant = 'zero' if fly == P.IDENTITY_FLY else P.INPUT_VARIANT
        if isinstance(r.get('input_variant'), str) and r['input_variant'] != variant:
            bad.append(r['tag'])
            continue
        key = (inp, fly)
        if key not in frames:
            frames[key] = I.zero_deviation_input(inp) if fly == P.IDENTITY_FLY else I.input_fly(fly, inp)
        if want.get(key) is None:
            want[key] = I.frame_sha256(frames[key])
        if r.get('input_sha256') == want[key]:
            n_bit += 1
            continue
        x, w = None, frames[key]
        for d in run_dirs(r):
            f = Path(d) / f"{r['tag']}_orn.parquet"
            if f.exists():
                x = pd.read_parquet(f)
                break
        if x is None or x.shape != w.shape or [str(i) for i in x.index] != [str(i) for i in w.index]:
            bad.append(r['tag'])
            continue
        diff = float(np.max(np.abs(x.to_numpy(dtype=float) - w.to_numpy(dtype=float))))
        if not np.isfinite(diff) or diff > M.INPUT_ATOL:
            bad.append(r['tag'])
        else:
            n_tol += 1
            worst = max(worst, diff)
    return bad, dict(n_bitwise=n_bit, n_within_atol=n_tol, max_abs_diff=worst)


# ---------------------------------------------------------------------------
# the sets beside (disco's set readings)

class SetViews:
    """Each run's views at validation2's sets of flies (disco's `set_reading` and `read_run_at_set`), collected while
    the runs are read at the six; a set whose reading is not available is dropped, with why.

    Attributes: readings (set -> disco's SetReading), why (set -> why it is not read), views (set -> (setting, kind) ->
    a list of dicts tag, wiring, fly, views, score; kind 'population' or 'lab')."""

    def __init__(self, sets: Sequence[str] = SETS_READ):
        self.readings: Dict[str, object] = {}
        self.why: Dict[str, str] = {}
        for s in sets:
            try:
                self.readings[s] = P.set_reading(s)
            except NotImplementedError:
                self.why[s] = "disco's set_reading is not implemented yet"
            except Exception as e:      # beside, classing nothing: recorded, the score goes on
                self.why[s] = f'set_reading: {type(e).__name__}: {e}'
        self.views: Dict[str, Dict[Tuple[str, str], List[dict]]] = {s: {} for s in self.readings}

    def drop(self, s: str, why: str) -> None:
        self.readings.pop(s, None)
        self.views.pop(s, None)
        self.why[s] = why

    def read(self, setting: str, kind: str, tag: str, wiring: str, fly: str, run) -> None:
        """Reads one run at every set still available."""
        for s in list(self.readings):
            try:
                v, sc = P.read_run_at_set(run, wiring, self.readings[s])
            except NotImplementedError:
                self.drop(s, "disco's read_run_at_set is not implemented yet")
                continue
            except Exception as e:      # beside, classing nothing: recorded, the score goes on
                self.drop(s, f'read_run_at_set ({tag}): {type(e).__name__}: {e}')
                continue
            self.views[s].setdefault((setting, kind), []).append(dict(tag=tag, wiring=wiring, fly=fly, views=v,
                                                                      score=sc))


def _views_of(score) -> Dict[str, float]:
    """A kcq.population_fit `Score` as {strength, sharing, breadth, all_views}."""
    v = getattr(score, 'views', {}) or {}
    return dict(strength=float(v.get('strength', np.nan)), sharing=float(v.get('sharing', np.nan)),
                breadth=float(v.get('breadth', np.nan)), all_views=float(getattr(score, 'error', np.nan)))


def sets_rows(ctx: SetViews, six: pd.DataFrame) -> Tuple[pd.DataFrame, dict]:
    """The populations and the wirings' mean views at each set read (beside, classing nothing): per set, setting and
    kind, the runs' mean views (`mean_views`) scored with the set's reference, each view's error, the mean of the runs'
    own strength errors and the rank of the nine on strength; and per set the order of the nine on strength, its ρ with
    the order at the six as scored (per view, for the populations and for the wirings' mean views; `six`, indexed by
    setting with '<view>_population' and '<view>_lab_common'), its ρ on strength with set k read alike (by its own
    reading, where read), and ρ between the populations and the wirings' mean views at that set."""
    from kcq import population_fit as PF
    rows = []
    for s, groups in ctx.views.items():
        ref = ctx.readings[s].ref
        for (setting, kind), items in groups.items():
            sc = PF.score_views(PF.mean_views([x['views'] for x in items]), ref)
            own = [_views_of(x['score'])['strength'] for x in items]
            rows.append(dict(set=s, setting=setting, kind=kind, n_runs=len(items),
                             wirings=' '.join(w for w in P.WIRINGS if w in {x['wiring'] for x in items}),
                             **_views_of(sc), mean_run_strength=float(np.nanmean(own)) if own else np.nan))
    df = pd.DataFrame(rows)
    summary: Dict[str, dict] = {}
    if not len(df):
        return df, dict(sets={}, skipped=dict(ctx.why))
    df['rank_strength'] = df.groupby(['set', 'kind'])['strength'].rank(method='average')
    in_set = lambda s, kind: df[(df['set'] == s) & (df['kind'] == kind)].set_index('setting').reindex(list(NINE))
    for s in ctx.views:
        rec: Dict[str, object] = {}
        for kind, suffix in (('population', 'population'), ('lab', 'lab_common')):
            x = in_set(s, kind)
            ok = x.strength.notna()
            rec[f'order_{kind}'] = list(x[ok].strength.sort_values(kind='stable').index)
            rec[f'n_{kind}'] = int(ok.sum())
            for v in VIEWS:
                rec[f'rho_{kind}_vs_six_{v}'] = D._rho(x[v], six.reindex(list(NINE))[f'{v}_{suffix}'])
        pop, lab = in_set(s, 'population'), in_set(s, 'lab')
        rec['rho_population_vs_lab_strength'] = D._rho(pop.strength, lab.strength)
        if s != 'k' and 'k' in ctx.views:
            rec['rho_population_vs_k_own_strength'] = D._rho(pop.strength, in_set('k', 'population').strength)
            rec['rho_lab_vs_k_own_strength'] = D._rho(lab.strength, in_set('k', 'lab').strength)
        summary[s] = rec
    return df, dict(sets=summary, skipped=dict(ctx.why))


# ---------------------------------------------------------------------------
# the identities

def _max_diff(a, b) -> float:
    """The largest |a - b| over the entries both define (inf where one defines an entry the other does not, 0 where
    neither defines any)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or (np.isfinite(a) != np.isfinite(b)).any():
        return float('inf')
    ok = np.isfinite(a)
    return float(np.max(np.abs(a[ok] - b[ok]))) if ok.any() else 0.0


def path_identity_rows(lab_sides: Mapping[str, object], comparisons: Mapping[str, Optional[dict]],
                       panels: Optional[Mapping[str, pd.DataFrame]] = None, part_a: Optional[pd.DataFrame] = None,
                       e150_pops: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The identity of the path: per setting of the nine, its lab runs on T read here (`lab_sides`, E147 `Side`s)
    against what the experiments scored at validation2's somata: each wiring's strength error against its
    experiment's score_panels.csv (`panels`, `panel_scores`), the mean over T against the class record's 'arm'
    (`comparisons`), every view on every wiring against E150's part-A views (`part_a`, `part_a_errors`), and for F, K and
    A1 the error of the wirings' mean view on every view against E150's score_part_b_populations.csv (`e150_pops`);
    'n_checks' those made, 'ok' all within IDENTITY_TOL (False with fewer than four wirings or no check)."""
    from experiments import E147_megamat_input_flies as M
    rows = []
    for name in NINE:
        sd = lab_sides.get(name)
        rec: Dict[str, object] = dict(setting=name, lab_setting=LAB_SETTING[name])
        if sd is None or not len(sd):
            rows.append(dict(rec, n_wirings=0, n_checks=0, ok=False, why='no lab run read'))
            continue
        sc = M.side_scores(sd)
        ws = [str(w) for w in sd.wiring]
        rec.update(n_wirings=len(ws), wirings=' '.join(ws), mean_here=float(sc.view_strength.mean()))
        diffs = {}
        exp, arm = SCORED_RECORD[name]
        t = (panels or {}).get(exp)
        if t is not None:
            t = t[t.arm == arm].drop_duplicates('wiring', keep='last').set_index('wiring')
            if set(ws) <= set(t.index):
                col = 'view_strength' if 'view_strength' in t.columns else 'error'
                diffs['max_wiring_diff_panels'] = _max_diff(sc.view_strength.to_numpy(dtype=float),
                                                            t.loc[ws, col].to_numpy(dtype=float))
        cmp = comparisons.get(name)
        if cmp and cmp.get('arm') is not None:
            rec['mean_scored'] = float(cmp['arm'])
            diffs['mean_diff_scored'] = abs(rec['mean_here'] - rec['mean_scored'])
        if part_a is not None:
            pa = part_a[part_a['name'] == LAB_SETTING[name]].drop_duplicates('wiring', keep='last').set_index('wiring')
            if set(ws) <= set(pa.index):
                here = sc.reindex(columns=['view_strength', 'view_sharing', 'view_breadth', 'error']).to_numpy(
                    dtype=float)
                there = pa.loc[ws, ['strength', 'sharing', 'breadth', 'all']].to_numpy(dtype=float)
                diffs['max_view_diff_part_a'] = _max_diff(here, there)
        pop = M.population_score(sd)
        for v, col in I.VIEW_COLUMNS:
            rec[f'{v}_common_here'] = float(pop.get(col, np.nan))
        if name in E150_NAME and e150_pops is not None:
            e = e150_pops[(e150_pops.population == f'{E150_NAME[name]}/{INPUT}') & (e150_pops.reading == READING)]
            if len(e):
                e = e.iloc[-1]
                for v, _ in I.VIEW_COLUMNS:
                    rec[f'{v}_common_e150'] = float(e[f'{v}_lab_common'])
                diffs['common_diff_e150'] = _max_diff([rec[f'{v}_common_here'] for v, _ in I.VIEW_COLUMNS],
                                                      [rec[f'{v}_common_e150'] for v, _ in I.VIEW_COLUMNS])
        rec.update(diffs)
        rec['n_checks'] = len(diffs)
        rec['ok'] = bool(len(ws) == len(T_WIRINGS) and diffs and all(np.isfinite(d) and d <= IDENTITY_TOL
                                                                       for d in diffs.values()))
        rows.append(rec)
    return pd.DataFrame(rows)


def e150_reads_identity(pops: pd.DataFrame, paired: Mapping[str, dict]) -> dict:
    """F, K and A1's populations read here against E150's part B (score_part_b_populations.csv: the population and the
    wirings' mean view on every view, the number of model flies) and K minus F against E150's
    (score_part_b_paired.csv: the mean change and its standard error); 'ok' None where E150's tables are not saved."""
    out: Dict[str, object] = {}
    ep, pp = e150_table('populations'), e150_table('paired')
    diffs = []
    if ep is not None and len(pops):
        for name, src in E150_NAME.items():
            e = ep[(ep.population == f'{src}/{INPUT}') & (ep.reading == READING)]
            h = pops[pops.setting == name]
            if not len(e) or not len(h) or not int(h['n_model_flies'].iloc[-1]):
                continue
            e, h = e.iloc[-1], h.iloc[-1]
            cols = [f'{v}_{x}' for v in VIEWS for x in ('population', 'lab_common')]
            d = _max_diff([float(h[c]) for c in cols], [float(e[c]) for c in cols])
            same_n = int(h['n_model_flies']) == int(e['n_model_flies'])
            out[name] = dict(max_diff=d, same_n_model_flies=same_n)
            diffs.append(d if same_n else np.inf)
    kf = paired.get('K_minus_F') or {}
    if pp is not None and kf.get('n'):
        e = pp[(pp['change'] == 'K_minus_F') & (pp['reading'] == READING)]
        if len(e):
            e = e.iloc[-1]
            d = max(abs(float(kf['mean_change']) - float(e['mean_change'])), abs(float(kf['se']) - float(e['se'])))
            out['K_minus_F'] = dict(max_diff=d, same_n=int(kf['n']) == int(e['n']), mean_change_e150=float(e['mean_change']),
                                    se_e150=float(e['se']))
            diffs.append(d if int(kf['n']) == int(e['n']) else np.inf)
    out['ok'] = bool(all(d <= IDENTITY_TOL for d in diffs)) if diffs else None
    return out


# ---------------------------------------------------------------------------
# the order, the contrasts, the outcomes

def _classed(pops: pd.DataFrame, name: str) -> bool:
    x = pops[pops.setting == name] if len(pops) else pops
    return bool(len(x) and not bool(x.no_class.iloc[-1]) and x.stand_in.iloc[-1] != 'no class')


def order_agreement(pops: pd.DataFrame) -> Tuple[dict, pd.DataFrame]:
    """The agreement of the two orders over the nine (the entry's class "the order stands through the input flies"):
    Spearman ρ between the populations' strength errors and the wirings' mean views' strength errors at the lab's input
    (ORDER_STANDS_RHO), its class (no class unless all nine populations have a class), the two orders (lowest error
    first) and the order as scored, ρ on the other views beside and ρ with the errors as scored; and the table of the
    nine with their ranks."""
    t = pops.set_index('setting').reindex(list(NINE)) if len(pops) else pd.DataFrame(index=list(NINE))
    for c in [f'{v}_{x}' for v in VIEWS for x in ('population', 'lab_common')] + ['scored_mean_T']:
        if c not in t.columns:
            t[c] = np.nan
    rho = D._rho(t.strength_population, t.strength_lab_common)
    n = int((t.strength_population.notna() & t.strength_lab_common.notna()).sum())
    all_classed = all(_classed(pops, s) for s in NINE)
    cls = (ORDER_CLASSES[0] if rho >= ORDER_STANDS_RHO else ORDER_CLASSES[1]) \
        if all_classed and n == len(NINE) and np.isfinite(rho) else 'no class'
    order = lambda col: list(t[col].dropna().sort_values(kind='stable').index)
    rec = dict(rho=rho, n=n, threshold=ORDER_STANDS_RHO, cls=cls, all_classed=bool(all_classed),
               unclassed=[s for s in NINE if not _classed(pops, s)],
               order_population=order('strength_population'), order_lab=order('strength_lab_common'),
               order_as_scored=order('scored_mean_T'),
               rho_views={v: D._rho(t[f'{v}_population'], t[f'{v}_lab_common']) for v in VIEWS},
               rho_population_vs_as_scored=D._rho(t.strength_population, t.scored_mean_T),
               rho_lab_vs_as_scored=D._rho(t.strength_lab_common, t.scored_mean_T))
    tab = pd.DataFrame(dict(setting=list(NINE), strength_population=t.strength_population.to_numpy(dtype=float),
                            strength_lab_common=t.strength_lab_common.to_numpy(dtype=float),
                            scored_mean_T=t.scored_mean_T.to_numpy(dtype=float)))
    for c, r in (('strength_population', 'rank_population'), ('strength_lab_common', 'rank_lab'),
                 ('scored_mean_T', 'rank_as_scored')):
        tab[r] = tab[c].rank(method='average')
    for v in VIEWS[1:]:
        tab[f'{v}_population'] = t[f'{v}_population'].to_numpy(dtype=float)
        tab[f'{v}_lab_common'] = t[f'{v}_lab_common'].to_numpy(dtype=float)
    tab['classed'] = [_classed(pops, s) for s in NINE]
    return rec, tab


def contrasts(sides: Mapping[str, object], comparisons: Mapping[str, Optional[dict]], pops: pd.DataFrame
              ) -> Tuple[Dict[str, dict], pd.DataFrame]:
    """The contrasts paired by model fly on T (CONTRASTS; E150's `paired_change`), each with its counterpart as scored
    (E150's `scored_difference` of the two settings' comparisons at validation2); no class when either population has
    none; and their table."""
    out: Dict[str, dict] = {}
    rows = []
    for cname, a, b in CONTRASTS:
        sa, sb = sides.get(a), sides.get(b)
        scored = I.scored_difference(comparisons.get(a), comparisons.get(b))
        if sa is None or sb is None or not len(sa) or not len(sb):
            v = dict(n=0, stands=None, turns=None, no_class=True, why='a population is not read',
                     scored_change=(scored or {}).get('change'))
        else:
            v = I.paired_change(sa, sb, scored, T_WIRINGS, no_class=not (_classed(pops, a) and _classed(pops, b)))
        if v.get('scored_change') is None and scored is not None:
            v.update(scored_change=float(scored['change']), scored_se=float(scored['se']), spread=float(scored['spread']))
        v.update(a=a, b=b)
        out[cname] = v
        rows.append(dict(contrast=cname, a=a, b=b, **{x: v.get(x) for x in (
            'n', 'n_wirings', 'n_flies', 'mean_change', 'se', 'se_over_input_flies', 'se_over_wirings', 'scored_change',
            'scored_se', 'spread', 'se_multiples', 'stands', 'turns', 'no_class', 'n_model_flies_worse')},
            scored_improves=(v.get('scored') or {}).get('improves'),
            scored_worse=(v.get('scored') or {}).get('worse_than_spread'),
            through_improves=(v.get('through') or {}).get('improves'),
            through_worse=(v.get('through') or {}).get('worse_than_spread')))
    return out, pd.DataFrame(rows)


def outcomes(order: Mapping, paired: Mapping[str, dict], fails: Sequence[str]) -> dict:
    """The entry's outcomes (h), (i) and (j) read off part B (a description; nothing follows by itself): (h) the order of
    the nine turns on the reading of the model (its class 'the order turns'; None without a class); (i) the dose, D5.8
    minus B, does not stand through the input flies (None without a class); (j) an identity fails (`fails`)."""
    cls = order.get('cls')
    dose = paired.get(DOSE) or {}
    st = dose.get('stands')
    return dict(h=None if cls == 'no class' else bool(cls == ORDER_CLASSES[1]), h_rho=order.get('rho'), h_class=cls,
                h_order_population=order.get('order_population'), h_order_lab=order.get('order_lab'),
                i=None if st is None else bool(not st), i_contrast=DOSE, i_mean_change=dose.get('mean_change'),
                i_se=dose.get('se'), i_scored_change=dose.get('scored_change'),
                j=bool(fails), j_what=list(fails))


def outcome_letters(o: Mapping) -> Dict[str, dict]:
    """The letters of (h), (i) and (j) that apply (True in `o`), each with its readings ('<letter>_...' of `o`): disco's
    `part_score` reads the letters from the keys."""
    return {k: {kk: v for kk, v in o.items() if kk.startswith(f'{k}_')} for k in ('h', 'i', 'j') if o.get(k) is True}


# ---------------------------------------------------------------------------
# the score

def _loader(r: Mapping, info: dict, ctx: Optional[SetViews]):
    """A function loading a read (`load_point`) that records its rates, largest counts and parameters in `info` and
    reads it at the sets beside (`ctx`)."""
    def load():
        run = load_point(r)
        if run is None:
            raise FileNotFoundError(r['tag'])
        info[r['tag']] = I._run_record(run)
        if ctx is not None:
            ctx.read(r['setting'], 'population', r['tag'], r['wiring'], r['fly'], run)
        return run
    return load


def _side(runs: Mapping[str, tuple]):
    return I.read_panel_sides(runs, [READING]).get(READING) if runs else None


def read_lab(setting: str, ctx: Optional[SetViews] = None, pts: Optional[pd.DataFrame] = None
             ) -> Tuple[object, Dict[str, dict], Optional[dict]]:
    """One setting's lab runs on T read at the six (a `Side`, or None), their own records per wiring, read at the sets
    beside (`ctx`), and, for the six, its identity run against the lab run on P3 (None for F, K and A1)."""
    lr, lp = lab_runs(setting, T_WIRINGS)
    if ctx is not None:
        for tag, (w, f, run) in lr.items():
            ctx.read(setting, 'lab', tag, w, f, run)
    ident = identity_run(pts if pts is not None else pd.DataFrame(columns=list(POINT_COLUMNS)), setting, lr) \
        if setting in P.PART_B_SETTINGS else None
    return _side(lr), lp, ident


def _empty_population(name: str, n_unheld: int, reasons: Sequence[str]) -> dict:
    rec = dict(population=f'{name}/{INPUT}', reading=READING, role=I.READINGS_B[READING][1], n_model_flies=0,
               n_unheld=int(n_unheld), n_input_flies=0, no_class=True,
               no_class_reasons='; '.join(['no held read saved', *reasons]), stand_in='no class',
               input_fly_term='no class', model_flies='no class')
    for v in VIEWS:
        rec.update({f'{v}_population': np.nan, f'{v}_lab_common': np.nan})
    return rec


def _write(df: pd.DataFrame, name: str) -> Path:
    path = P.results_dir() / name
    tmp = path.with_name(f'.{path.name}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(path)
    return path


def score_part_b(lock: Optional[dict] = None, rows: Optional[pd.DataFrame] = None,
                 rows_e150: Optional[pd.DataFrame] = None, sets: Sequence[str] = SETS_READ) -> dict:
    """Part B's score (the entry's design item 9; no simulation): the module docstring's items 1 to 6 on whatever reads
    are saved, at validation2's somata against the six. Writes score_part_b_populations.csv,
    score_part_b_model_flies.csv, score_part_b_order.csv, score_part_b_paired.csv, score_part_b_sets.csv (where a set
    is read), score_part_b_realism.csv, score_part_b_identity.csv, score_part_b_identity_runs.csv and
    score_part_b_tables.md in disco's `results_dir()`; with no part-B read of E151 saved it writes nothing.

    Args:
        lock: E151's lock (disco's `require_lock('B')` when None); its 'files' name the class tables where it lists them.
        rows: E151's reads' rows in place of disco's `reads_table()` (tests).
        rows_e150: E150's reads' rows in place of E150's `reads_table()` (tests).
        sets: the sets read beside, each by its own reading (disco's `set_reading`; set k beside i and j).

    Returns:
        A JSON-able dict: the classes per setting, the order ('order': ρ, its class, the two orders), the contrasts
        ('paired'), the sets beside ('sets'), 'outcomes' (only the letters of (h), (i) and (j) that apply, each with its
        readings) and 'outcomes_read' (every letter's reading), the identities (the identity runs, the inputs, the path,
        E150's part B), 'choices' and 'files' (the tables written).
    """
    t0 = time.time()
    lock = P.require_lock('B') if lock is None else lock
    pts = available(points(P.reads_table() if rows is None else rows, D.reads_table() if rows_e150 is None else rows_e150))
    own_pts = pts[pts.source == 'E151'] if len(pts) else pts
    if not len(own_pts):
        return dict(n_reads=0, written=False, files=[],
                    note='no part-B read of E151 saved yet: nothing scored or written')
    want, input_info = expected_inputs(lock)
    bad, input_check = check_inputs(pts, want)
    input_check.update(input_info)
    tables = class_tables(lock)
    cmps = scored_comparisons(scored_records(tables))
    spread, guard = spreads_as_scored(tables)
    reads = pts[~pts.identity.astype(bool)]
    ctx = SetViews(sets) if sets else None
    info: Dict[str, dict] = {}
    own: Dict[Tuple[str, str, str], dict] = {}
    lab_sides, sides, ident_runs = {}, {}, {}
    for name in NINE:
        lab_sides[name], lp, ident = read_lab(name, ctx, pts)
        own.update({(name, INPUT, w): v for w, v in lp.items()})
        if ident is not None:
            ident_runs[name] = ident
        g = reads[reads.setting == name]
        use = g[g.held.astype(bool)]
        sides[name] = _side({r['tag']: (r['wiring'], r['fly'], _loader(r, info, ctx)) for r in use.to_dict('records')})
        print(f'score_part_b: {name} read ({len(use)} held, {len(g) - len(use)} unheld; {time.time() - t0:.0f} s)',
              flush=True)
    ident = path_identity_rows(lab_sides, cmps, panel_scores(), part_a_errors(lock), e150_table('populations'))
    path_ok = dict(zip(ident.setting, ident.ok.astype(bool)))
    poprows, flyrows = [], []
    for name in NINE:
        g = reads[reads.setting == name]
        n_unheld = int((~g.held.astype(bool)).sum())
        missing = sorted(planned_tags(name) - set(g.tag))
        reasons = [f'{len(missing)} planned reads missing'] if missing else []
        nb = len(set(bad) & set(g.tag))
        if nb:
            reasons.append(f"{nb} reads whose input is not the lock's")
        ir = ident_runs.get(name)
        if ir is not None and ir.get('passed') is not True:
            reasons.append('the identity run fails' if ir.get('passed') is False else 'the identity run is not saved')
        if not path_ok.get(name, False):
            reasons.append("the path's identity fails")
        sd, lab = sides.get(name), lab_sides.get(name)
        if sd is None or not len(sd):
            rec = _empty_population(name, n_unheld, reasons)
        else:
            lab_ws = I.subset_wirings(lab, [w for w in T_WIRINGS if w in set(sd.wiring)]) if lab is not None else None
            rec, per = I.population_record(f'{name}/{INPUT}', READING, sd, lab_ws, spread, guard, n_unheld,
                                           reasons=reasons)
            flyrows.append(per.assign(setting=name))
        cmp = cmps.get(name) or {}
        rec.update(setting=name, source=P.NINE_PART_B[name][0], n_missing=len(missing),
                   scored_mean_T=float(cmp['arm']) if cmp.get('arm') is not None else np.nan,
                   scored_change_vs_family=float(cmp['change']) if cmp.get('change') is not None else np.nan)
        poprows.append(rec)
    pops = pd.DataFrame(poprows)
    order, order_tab = order_agreement(pops)
    paired, paired_rows = contrasts(sides, cmps, pops)
    e150_ident = e150_reads_identity(pops, paired)
    six = pops.set_index('setting')
    set_tab, set_summary = sets_rows(ctx, six) if ctx is not None else (pd.DataFrame(), dict(sets={}, skipped={}))
    realism = I.realism_rows(reads, info, own)
    fails = [f'the identity run of {s}' for s, v in ident_runs.items() if v.get('passed') is False]
    if bad:
        fails.append(f"{len(bad)} reads whose input is not the lock's")
    if input_info.get('e151_lock_agrees') is False:
        fails.append("E151's lock's input hashes differ from E150's")
    fails += [f"the path's identity of {s}" for s, ok in path_ok.items() if not ok]
    if e150_ident.get('ok') is False:
        fails.append("F, K and A1's populations or K minus F read here differ from E150's part B")
    o = outcomes(order, paired, fails)
    res: Dict[str, object] = dict(
        time=time.strftime('%Y-%m-%d %H:%M'), n_reads=int(len(own_pts)),
        n_identity=int(own_pts.identity.astype(bool).sum()), n_reads_e150=int((pts.source == 'E150').sum()),
        lock_sha256=(lock or {}).get('sha256'), groups={g: int(n) for g, n in reads.group.value_counts().items()},
        n_unheld={g: int((~x.held.astype(bool)).sum()) for g, x in reads.groupby('group')},
        spread_as_scored=spread, spread_as_scored_all_views=guard, bad_inputs=bad, input_check=input_check,
        identity_runs=ident_runs,
        path_identity=dict(ok=bool(ident.ok.all()), failed=[s for s, ok in path_ok.items() if not ok],
                           max_diff=float(np.nanmax(ident[[c for c in ident.columns if 'diff' in c]].to_numpy(
                               dtype=float))) if any('diff' in c for c in ident.columns) else None),
        e150_identity=e150_ident,
        classes={r.setting: dict(stand_in=r.stand_in, input_fly_term=r.input_fly_term, model_flies=r.model_flies,
                                 n_model_flies=int(r.n_model_flies), n_unheld=int(r.n_unheld),
                                 n_missing=int(r.n_missing), no_class_reasons=r.no_class_reasons)
                 for r in pops.itertuples()},
        unclassed=[s for s in NINE if not _classed(pops, s)], order=order, paired=paired,
        sets=set_summary, outcomes_read=o, outcomes=outcome_letters(o), choices=list(CHOICES))
    files = [_write(pops, 'score_part_b_populations.csv')]
    if flyrows:
        files.append(_write(pd.concat(flyrows, ignore_index=True), 'score_part_b_model_flies.csv'))
    files.append(_write(order_tab, 'score_part_b_order.csv'))
    files.append(_write(paired_rows, 'score_part_b_paired.csv'))
    if len(set_tab):
        files.append(_write(set_tab, 'score_part_b_sets.csv'))
    if len(realism):
        files.append(_write(realism, 'score_part_b_realism.csv'))
    files.append(_write(ident, 'score_part_b_identity.csv'))
    files.append(_write(pd.DataFrame(list(ident_runs.values())), 'score_part_b_identity_runs.csv'))
    files.append(write_tables(res, pops, order_tab, paired_rows, set_tab, realism, ident))
    res['files'] = [str(f) for f in files]
    res['written'] = True
    res['seconds'] = round(time.time() - t0, 1)
    print(f'score_part_b done in {time.time() - t0:.0f} s', flush=True)
    return I._clean(json.loads(json.dumps(res, default=I._json_default)))


def write_tables(res: Mapping, pops: pd.DataFrame, order_tab: pd.DataFrame, paired_rows: pd.DataFrame,
                 set_tab: pd.DataFrame, realism: pd.DataFrame, ident: pd.DataFrame) -> Path:
    """score_part_b_tables.md: the nine's populations on strength, the other views beside, the order, the contrasts,
    the sets beside, the identities, realism per population, the outcomes and the readings where the entry is silent."""
    md = I._md
    sel = lambda df, cols: df[[c for c in cols if c in df.columns]]
    lines = ["## Part B: the nine calyx settings with validation2's own ORN flies", '',
             f"Generated by {MODULE} at {H.code_commits()['queue_commit'][:7]} ({res['time']}) from {res['n_reads']} "
             f"reads of E151 ({res['n_identity']} identity) and {res['n_reads_e150']} of E150 (F, K, A1). Validation2's "
             "somata against the six flies that every score uses; strength by odor in one-fly units, lower is better.",
             '']
    lines += ['### The populations of model flies (strength by odor, on T)', '',
              md(sel(pops, ['setting', 'n_model_flies', 'n_unheld', 'n_missing', 'strength_population',
                            'strength_lab_common', 'scored_mean_T', 'spread_as_scored', 'stand_in',
                            'strength_mean_model_fly', 'strength_spread_model_flies', 'strength_term_input_fly',
                            'strength_term_wiring', 'input_fly_term', 'strength_against_others_mean', 'model_flies'])),
              '']
    if (pops.no_class_reasons.astype(str) != '').any():
        lines += [f'- {r.setting}: no class ({r.no_class_reasons})' for r in pops.itertuples() if r.no_class_reasons]
        lines += ['']
    lines += ['### The other views, beside', '',
              md(sel(pops, ['setting', *(f'{v}_{x}' for v in VIEWS[1:] for x in ('population', 'lab_common')),
                            'spread_as_scored_all_views'])), '']
    o = res['order']
    lines += ['### The agreement of the two orders over the nine', '', md(order_tab), '',
              f"- ρ on strength between the populations and the wirings' mean views at the lab's input: "
              f"{_fmt(o['rho'])} over {o['n']} settings, threshold {o['threshold']}: **{o['cls']}**",
              f"- the populations' order: {' < '.join(o['order_population'])}",
              f"- the wirings' mean views' order: {' < '.join(o['order_lab'])}",
              f"- the order as scored (mean over T): {' < '.join(o['order_as_scored'])}",
              '- ρ beside: ' + ', '.join(f'{v} {_fmt(r)}' for v, r in o['rho_views'].items())
              + f"; the populations against the errors as scored {_fmt(o['rho_population_vs_as_scored'])}", '']
    lines += ['### The contrasts paired by model fly (on T)', '',
              md(sel(paired_rows, ['contrast', 'n', 'mean_change', 'se', 'se_over_input_flies', 'se_over_wirings',
                                   'scored_change', 'spread', 'stands', 'scored_improves', 'scored_worse',
                                   'through_improves', 'through_worse', 'turns'])), '']
    lines += ['### Beside, classing nothing: the nine against sets i and j (and set k by its own reading)', '']
    if len(set_tab):
        lines += [md(set_tab), '']
        for s, rec in res['sets']['sets'].items():
            lines.append(f"- set {s}: populations {' < '.join(rec['order_population'])}; ρ with the six's order "
                         f"{_fmt(rec['rho_population_vs_six_strength'])} (the wirings' mean views "
                         f"{_fmt(rec['rho_lab_vs_six_strength'])}); populations against the wirings' mean views at the "
                         f"set {_fmt(rec['rho_population_vs_lab_strength'])}"
                         + (f"; ρ with set k by its own reading {_fmt(rec['rho_population_vs_k_own_strength'])}"
                            if 'rho_population_vs_k_own_strength' in rec else ''))
        lines += ['']
    lines += [f'- set {s} not read: {why}' for s, why in res['sets']['skipped'].items()] + ['']
    runs = pd.DataFrame(list(res['identity_runs'].values()))
    lines += ["### The identity of the path (the lab's input read here)", '', md(ident), '',
              '### The identity runs (step 6) and the inputs', '',
              md(runs) if len(runs) else '- no identity run saved', '', '```',
              json.dumps(dict(bad_inputs=res['bad_inputs'], input_check=res['input_check'],
                              e150_identity=res['e150_identity']), indent=1, default=I._json_default), '```', '']
    if len(realism):
        s = realism[realism.kind == 'population'].astype({'n_reads': int, 'n_unheld': int})
        cols = ['group', 'n_reads', 'n_unheld', 'rate_on', 'operating_point_on', 'rate_off', 'operating_point_off',
                'thr_vs_own_min', 'thr_vs_own_max', 'apl_vs_own_min', 'apl_vs_own_max', 'max_count_on',
                'max_count_off']
        lines += ['### Realism per population (every read in score_part_b_realism.csv)', '', md(sel(s, cols)), '']
    lines += ['### Outcomes (h), (i) and (j) (a description; nothing follows by itself)', '', '```',
              json.dumps(res['outcomes_read'], indent=1, default=I._json_default), '```', '',
              '### Readings where the entry is silent', '', *(f'- {c}' for c in CHOICES), '']
    path = P.results_dir() / 'score_part_b_tables.md'
    path.write_text('\n'.join(lines))
    return path


def _fmt(x, spec: str = '.3f') -> str:
    try:
        return format(float(x), spec) if np.isfinite(float(x)) else '–'
    except (TypeError, ValueError):
        return '–'


def lab_path_identity(lock: Optional[Mapping] = None) -> pd.DataFrame:
    """The real-data check of the score's path (no part-B read needed): the nine's lab runs on T read as `score_part_b`
    reads them, against the class tables, the experiments' score_panels.csv, E150's part-A views and E150's part B
    (`path_identity_rows`)."""
    sides = {}
    for name in NINE:
        sides[name] = _side(lab_runs(name, T_WIRINGS)[0])
        print(f'path_identity: {name} read', flush=True)
    cmps = scored_comparisons(scored_records(class_tables(lock)))
    return path_identity_rows(sides, cmps, panel_scores(), part_a_errors(lock), e150_table('populations'))


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('score_b', 'path_identity'))
    a = ap.parse_args(argv)
    if a.part == 'path_identity':
        t = lab_path_identity()
        with pd.option_context('display.width', 250, 'display.max_columns', 40):
            print(t.to_string(), flush=True)
        print(f"path identity: {'ok' if t.ok.all() else 'FAILS for ' + ', '.join(t[~t.ok].setting)}", flush=True)
        return
    print(json.dumps(score_part_b(), indent=1, default=I._json_default)[:20000], flush=True)


if __name__ == '__main__':
    main()

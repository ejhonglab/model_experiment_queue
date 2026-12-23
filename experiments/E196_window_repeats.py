#!/usr/bin/env python3
"""E196's per-repeat windows: amendment a1's early and late samples at the megamat ORN terminals and PN dendrites, one
row per fly, glomerulus, odor and repeat, saved for the fall made at the PN stage over the pulse (E205, which reads no
trace itself; asked by viki in chat.md 2026-12-22 19:05, notes/E205_rulings.md point 8). Code by hal's Opus code
subagent.

The values are E196's own: `stage_windows` (with `a1_samples`, `pair_masks` and the functions it already uses),
imported from experiments/E196_input_pulse_windows.py unchanged, so E196's module, lock and results keep their hashes;
no reading of E196 changes, and no model runs. The traces (Tom's megamat ORN and PN-dendrite recordings) are read only
through E196's functions, and the script refuses to run unless E196's committed lock records Tom's word that the queue
may read them (E196's `require_traces_allowed`; his word of 2026-12-22, docs/decisions.md), or while this checkout has
uncommitted changes (so that the provenance's `queue_dirty` is false).

Writes, in the shared directory's data/megamat_orn_pn_windows/ (E196's `windows_dir`):
- window_repeats.csv (REPEAT_COLUMNS, COLUMN_WORDS): every row of `stage_windows`' long rows, in their order;
- window_repeats.json: the columns, the file's rows and sha256, and the checks on the file as read back with pandas'
  round-trip parser (`read_exact`; the same checks on pandas' default parser beside):
  1. its trial means (`trial_means`, E196's part_windows' aggregation) equal window_tables.csv entry for entry, with
     tolerance 0 (`compare_tables`);
  2. E196's reader on the windows rebuilt from it (`reader_on`: `fly_arrays`, `boot_draws`, `stage_reading`) returns
     results/E196_input_pulse_windows/windows.json exactly on READER_KEYS at both stages (`compare_reader`): responders
     kept, the form index, their halves and intervals; beside, each odor's late over early on the flies pooled against
     windows_odors.csv (`compare_odors`); what the file cannot give is in NOT_FROM_FILE;
  3. window_tables.csv, windows.json and windows_odors.csv are untouched (sha256 before and after).

Usage (from the repository root):
    nice -n 10 ./venv/bin/python -u -m experiments.E196_window_repeats
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E196_input_pulse_windows as E196

SCRIPT = 'experiments/E196_window_repeats.py'
ASKED = ("viki for E205 (chat.md 2026-12-22 19:05; notes/E205_rulings.md point 8, ruled by a Fable subagent, "
         "claude-fable-5-2, spawned from viki 2026-12-22 18:43)")
OUT_NAME = 'window_repeats.csv'
CHECK_NAME = 'window_repeats.json'
TABLES_NAME = 'window_tables.csv'
KEYS = ('stage', 'fly', 'unit', 'odor')
REPEAT_COLUMNS = KEYS + ('repeat', 'recording', 'trial', 'early_dff', 'late_dff', 'early', 'late', 't_early',
                         't_late', 'repeat_read', 'pair_read')
COLUMN_WORDS: Dict[str, str] = {
    'stage': "'orn' (the ORN terminals, pebbled > GCaMP6f) or 'pn_dendrite' (the PN dendrites, GH146 > GCaMP6f)",
    'fly': "'<date>/<fly_num>' as the loaders' tables name it (the flies E196's step 1 read)",
    'unit': "the glomerulus (the loader's ROI name; the loader's glomeruli of the fly that a recording holds)",
    'odor': 'the megamat abbreviation (all at 10^-3)',
    'repeat': "the trial's place among its recording's trials of the odor (0, 1, 2), as al_analysis numbers them",
    'recording': "the recording (analysis_intermediates/<date>/<fly_num>/<recording>)",
    'trial': "the trial's index in the recording",
    'early_dff': "amendment a1's early sample (frame mid-time 0.5 <= t < 1.25 s after the valve's rise), dF/F against "
                 "the trial's pre-odor mean; empty where the repeat or the pair is not read",
    'late_dff': "a1's late sample (t >= 2.0 s with the whole frame before the valve's fall), likewise",
    'early': "early_dff in noise units (the ROI's single-volume SD of the pre-odor dF/F about each trial's pre-odor "
             "mean, pooled over the recording's trials); a response is above 2",
    'late': 'late_dff in the same noise units',
    't_early': "the early sample's time, s after the valve's rise (empty where not read)",
    't_late': "the late sample's time, likewise",
    'repeat_read': 'the repeat holds both a1 samples',
    'pair_read': "a1's rule: two or more of the pair's repeats are read",
}
MEAN_COLUMNS = ('early_dff', 'late_dff', 'early', 'late', 't_early', 't_late')
COUNT_COLUMNS = ('repeats_read', 'pair_read')
TABLE_TOL = 0.0
READER_KEYS = ('flies', 'halves', 'kept', 'kept_halves', 'form', 'index_halves', 'pairs_read')
NOT_FROM_FILE: Dict[str, str] = {
    'entry_windows': "the entry's first and second samples inside the pulse (beside in E196, they turn nothing)",
    'rise_guard': 'the pooled course of every sample by its time, not only the a1 samples',
    'decay_tau_s': "the samples after the valve's fall",
    'carry_share': "each pair's lab-window response (which pairs are responders) and the decay",
}
STRING_DTYPES = {'stage': str, 'fly': str, 'unit': str, 'odor': str, 'recording': str}


def read_exact(path: Path) -> pd.DataFrame:
    """A table as written: every float by pandas' round-trip parser, the names as strings."""
    with open(path) as f:
        header = f.readline().rstrip('\n').split(',')
    return pd.read_csv(path, dtype={c: t for c, t in STRING_DTYPES.items() if c in header},
                       float_precision='round_trip')


def read_default(path: Path) -> pd.DataFrame:
    """A table by pandas' default float parser (beside: what a reader without the round-trip parser gets)."""
    with open(path) as f:
        header = f.readline().rstrip('\n').split(',')
    return pd.read_csv(path, dtype={c: t for c, t in STRING_DTYPES.items() if c in header})


def repeat_rows(long: pd.DataFrame) -> pd.DataFrame:
    """The file's rows from `stage_windows`' long rows (after E196's `pair_masks`): REPEAT_COLUMNS, in their order."""
    return long.loc[:, list(REPEAT_COLUMNS)].reset_index(drop=True)


def trial_means(rows: pd.DataFrame) -> pd.DataFrame:
    """Per stage (in the rows' order of stages), fly, unit and odor, E196's part_windows' aggregation of the columns
    the file holds: the means of MEAN_COLUMNS over the pair's rows (NaN where not read, so over its read repeats),
    'repeats_read' the count of its early values, 'pair_read' its first row's."""
    out = []
    for stage in pd.unique(rows['stage']):
        g = rows[rows['stage'] == stage].groupby(['fly', 'unit', 'odor'])
        agg = {c: (c, 'mean') for c in MEAN_COLUMNS}
        agg.update(repeats_read=('early', 'count'), pair_read=('pair_read', 'first'))
        out.append(g.agg(**agg).reset_index().assign(stage=stage))
    return pd.concat(out, ignore_index=True)


def compare_tables(means: pd.DataFrame, tables: pd.DataFrame, tol: float = TABLE_TOL) -> dict:
    """The file's trial means (`trial_means`) against window_tables.csv, entry for entry on KEYS: per column the entries
    that differ (by more than `tol`, or empty in one only), the largest absolute difference and whether every entry is
    equal (NaN equal to NaN); the keys in one table only; whether the rows come in the same order. 'passes' where no
    key and no entry differs."""
    k = list(KEYS)
    m = means.merge(tables, on=k, how='outer', suffixes=('_file', '_tables'), indicator=True)
    both = m[m['_merge'] == 'both']
    cols = {}
    for c in MEAN_COLUMNS:
        a, b = both[f'{c}_file'].to_numpy(dtype=float), both[f'{c}_tables'].to_numpy(dtype=float)
        na, nb = np.isnan(a), np.isnan(b)
        fin = ~na & ~nb
        d = np.abs(a[fin] - b[fin])
        differ = int((na != nb).sum() + (d > tol).sum())
        cols[c] = dict(entries=int(len(a)), filled=int(fin.sum()), differ=differ,
                       empty_in_one=int((na != nb).sum()), max_abs_diff=float(d.max()) if len(d) else 0.0,
                       exact=bool(np.array_equal(a, b, equal_nan=True)))
    for c in COUNT_COLUMNS:
        a, b = both[f'{c}_file'].astype(int).to_numpy(), both[f'{c}_tables'].astype(int).to_numpy()
        differ = int((a != b).sum())
        cols[c] = dict(entries=int(len(a)), differ=differ, exact=differ == 0)
    order = bool(len(means) == len(tables) and (means[k].to_numpy() == tables[k].to_numpy()).all())
    only_file, only_tables = int((m['_merge'] == 'left_only').sum()), int((m['_merge'] == 'right_only').sum())
    ok = only_file == 0 and only_tables == 0 and all(v['differ'] == 0 for v in cols.values())
    return dict(rows_file=int(len(means)), rows_tables=int(len(tables)), only_in_file=only_file,
                only_in_tables=only_tables, row_order_same=order, columns=cols, tolerance=tol,
                exact=bool(ok and all(v['exact'] for v in cols.values())), passes=bool(ok))


def rebuild_windows(rows: pd.DataFrame, odors: Sequence[str]) -> Dict[str, dict]:
    """One stage's windows as E196's reader takes them, from the file's rows of that stage: per fly (sorted) E196's
    `fly_arrays` (repeats x units x odors, noise units) on the fly's glomeruli as the file holds them (sorted, as the
    loaders' tables give them) and the megamat odors in the panel's order."""
    return {str(f): E196.fly_arrays(g, sorted(set(g['unit'].astype(str))), list(odors))
            for f, g in rows.groupby('fly', sort=True)}


def reader_on(rows: pd.DataFrame, odors: Sequence[str]) -> Dict[str, dict]:
    """E196's reader on the file: per stage (E196's STAGES) its `stage_reading` on the windows rebuilt from the rows
    (`rebuild_windows`), with E196's resamples (`boot_draws`) of the flies the file holds at each stage, and the pairs
    read; 'odors' holds each odor's late over early on the flies pooled (windows_odors.csv's rows)."""
    flies = {s: sorted(set(rows.loc[rows['stage'] == s, 'fly'].astype(str))) for s in E196.STAGES}
    draws = E196.boot_draws({s: len(flies[s]) for s in E196.STAGES})
    out = {}
    for s in E196.STAGES:
        x = rows[rows['stage'] == s]
        rd = E196.stage_reading(rebuild_windows(x, odors), x, list(odors), draws[s])
        rd['pairs_read'] = int(x[x['pair_read'].astype(bool)][['fly', 'unit', 'odor']].drop_duplicates().shape[0])
        out[s] = rd
    return out


def _differ(a, b, path: str) -> List[dict]:
    """The leaves of two JSON-like values that differ (numbers by value, the rest by equality), with their paths."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(dict(path=f'{path}.{k}', file=a.get(k, '<missing>'), saved=b.get(k, '<missing>')))
            else:
                out += _differ(a[k], b[k], f'{path}.{k}')
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [dict(path=path, file=f'{len(a)} items', saved=f'{len(b)} items')]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in _differ(x, y, f'{path}[{i}]')]
    num = (int, float)
    if isinstance(a, num) and isinstance(b, num) and not isinstance(a, bool) and not isinstance(b, bool):
        return [] if a == b else [dict(path=path, file=a, saved=b, abs_diff=abs(float(a) - float(b)))]
    return [] if a == b else [dict(path=path, file=a, saved=b)]


def named(rd: Mapping) -> dict:
    """The numbers a reading is quoted by: responders kept with its interval and halves, the form index with its
    interval, halves and class."""
    k, f = rd['kept'], rd['form']
    return dict(kept=k.get('late_over_early'), kept_lo=k.get('lo'), kept_hi=k.get('hi'),
                kept_halves=dict(rd['kept_halves']), index=f.get('index'), index_lo=f.get('lo'), index_hi=f.get('hi'),
                index_halves=dict(rd['index_halves']), form_class=(f.get('cls') or {}).get('written'))


def compare_reader(mine: Mapping[str, Mapping], saved: Mapping[str, Mapping]) -> dict:
    """E196's reader on the file (`reader_on`) against windows.json's stages, on READER_KEYS: per stage and key whether
    the JSON forms are equal (sorted keys, every float as written) and the leaves that differ; the named numbers of
    both. 'exact' where every key is equal at both stages."""
    stages = {}
    for s in E196.STAGES:
        m = E196._jsonable({k: mine[s][k] for k in READER_KEYS})
        v = {k: saved[s].get(k) for k in READER_KEYS}
        keys = {k: dict(equal=json.dumps(m[k], sort_keys=True) == json.dumps(v[k], sort_keys=True),
                        differ=_differ(m[k], v[k], k)) for k in READER_KEYS}
        stages[s] = dict(exact=all(x['equal'] for x in keys.values()), keys=keys, named_file=named(m),
                         named_saved=named(v))
    return dict(exact=all(x['exact'] for x in stages.values()), keys=list(READER_KEYS), stages=stages,
                not_from_file=NOT_FROM_FILE)


def compare_odors(mine: Mapping[str, Mapping], saved: pd.DataFrame) -> dict:
    """Beside: each odor's late over early on the flies pooled (E196's `odor_pooled` within `stage_reading`, on the
    file) against windows_odors.csv, entry for entry in the saved columns' order; 'exact' where every entry is equal
    (NaN equal to NaN)."""
    rows = pd.DataFrame([dict(r, stage=s) for s in E196.STAGES for r in mine[s]['odors']])
    cols = list(saved.columns)
    if list(rows.columns) != cols or len(rows) != len(saved):
        return dict(exact=False, why=f'columns {list(rows.columns)} and {len(rows)} rows against {cols} and '
                                     f'{len(saved)}')
    differ = {}
    for c in cols:
        a, b = rows[c], saved[c]
        if pd.api.types.is_numeric_dtype(b):
            n = int((~np.isclose(a.to_numpy(dtype=float), b.to_numpy(dtype=float), rtol=0, atol=0,
                                 equal_nan=True)).sum())
        else:
            n = int((a.astype(str).to_numpy() != b.astype(str).to_numpy()).sum())
        if n:
            differ[c] = n
    return dict(exact=not differ, rows=int(len(rows)), differ=differ)


def check_file(rows: pd.DataFrame, tables: pd.DataFrame, saved: Mapping[str, Mapping],
               odors_saved: Optional[pd.DataFrame], odors: Sequence[str]) -> dict:
    """The checks on the file's rows as read back: 'tables' (`compare_tables` on `trial_means`), 'reader'
    (`compare_reader` on `reader_on`), 'odors' (`compare_odors`, beside; None without windows_odors.csv), 'rows' (one
    row per fly, unit, odor and repeat, and the read rows' values)."""
    mine = reader_on(rows, odors)
    dup = int(rows.duplicated(list(KEYS) + ['repeat']).sum())
    read = rows['repeat_read'].astype(bool) & rows['pair_read'].astype(bool)
    vals = rows[list(MEAN_COLUMNS)]
    return dict(
        rows=dict(rows=int(len(rows)), duplicated_keys=dup, one_row_per_key=dup == 0, read=int(read.sum()),
                  read_all_filled=bool(vals[read].notna().all().all()),
                  unread_all_empty=bool(vals[~read].isna().all().all()),
                  by_stage={s: int((rows['stage'] == s).sum()) for s in E196.STAGES}),
        tables=compare_tables(trial_means(rows), tables),
        reader=compare_reader(mine, saved),
        odors=None if odors_saved is None else compare_odors(mine, odors_saved))


def numpy_kernels() -> dict:
    """numpy's version and SIMD features (baseline, found, not found), for the record."""
    out = dict(version=np.__version__)
    try:
        out.update(np.show_config(mode='dicts').get('SIMD Extensions') or {})
    except Exception as e:      # numpy before 1.26 has no mode='dicts'
        out['error'] = repr(e)
    return out


def run(log=print) -> dict:
    """Reads both stages' windows through E196's `stage_windows` (refused before E196's lock allows the traces, and
    while this checkout is dirty), writes window_repeats.csv, reads it back and writes window_repeats.json with the
    checks (`check_file`) and the provenance. Returns the record."""
    t0 = time.time()
    commits = H.code_commits()
    if commits.get('queue_dirty'):
        raise RuntimeError('this checkout has uncommitted changes: commit them first, so the provenance is clean')
    lock = E196.require_traces_allowed()
    wd, rd = E196.windows_dir(), E196.results_dir()
    watched = {TABLES_NAME: wd / TABLES_NAME, 'windows.json': rd / 'windows.json',
               'windows_odors.csv': rd / 'windows_odors.csv'}
    before = {k: E196._sha256_file(p) for k, p in watched.items() if p.exists()}
    parts = []
    for stage in E196.STAGES:
        sw = E196.stage_windows(stage, lock)
        parts.append(repeat_rows(sw['long']))
        log(f"{stage}: {len(parts[-1])} rows, {parts[-1]['fly'].nunique()} flies")
    rows = pd.concat(parts, ignore_index=True)
    wd.mkdir(parents=True, exist_ok=True)
    path = E196._write_csv(rows, OUT_NAME, wd)
    saved = E196._read_json(watched['windows.json'])['stages']
    tables = read_exact(watched[TABLES_NAME])
    odors_p = watched['windows_odors.csv']
    odors = list(E196._D().MEGAMAT_ODORS)
    checks = check_file(read_exact(path), tables, saved, read_exact(odors_p) if odors_p.exists() else None, odors)
    dflt = check_file(read_default(path), read_default(watched[TABLES_NAME]), saved,
                      read_default(odors_p) if odors_p.exists() else None, odors)
    after = {k: E196._sha256_file(p) for k, p in watched.items() if p.exists()}
    readme = wd / 'README.md'
    untouched = dict(before=before, after=after, same=before == after,
                     tables_sha256_in_readme=bool(readme.exists() and before.get(TABLES_NAME, '-') in
                                                  readme.read_text()))
    ok = bool(checks['rows']['one_row_per_key'] and checks['tables']['passes'] and checks['reader']['exact']
              and untouched['same'])
    rec = dict(
        what=("E196's per-repeat windows under amendment a1 at both stages, one row per fly, unit, odor and repeat, by "
              "E196's stage_windows unchanged"),
        asked_by=ASKED, script=SCRIPT, e196_script=E196.SCRIPT, lock_sha256=lock.get('sha256'),
        under='amendment a1', file=dict(path=E196._rel(path), rows=int(len(rows)), sha256=E196._sha256_file(path),
                                        columns=list(REPEAT_COLUMNS)),
        columns=COLUMN_WORDS, passes=ok,
        checks=dict(parser="pandas' round-trip parser (float_precision='round_trip')", **checks),
        default_parser=dict(tables_exact=dflt['tables']['exact'], reader_exact=dflt['reader']['exact'],
                            odors_exact=(dflt['odors'] or {}).get('exact'),
                            note="the same checks with pandas' default float parser, beside"),
        untouched=untouched,
        sources=dict(window_tables=E196._rel(watched[TABLES_NAME]), windows_json=E196._rel(watched['windows.json']),
                     windows_odors=E196._rel(odors_p)),
        e196_module_sha256=E196._sha256_file(H.HERE / E196.SCRIPT),
        e196_lock_file_sha256=E196._sha256_file(E196.LOCK_COPY),
        numpy_kernels=numpy_kernels(), host=E196._host(), time=E196._now(), seconds=round(time.time() - t0, 1),
        provenance=dict(code_commits=commits))
    E196._write_json(wd / CHECK_NAME, rec)
    for s in E196.STAGES:
        n = checks['reader']['stages'][s]['named_file']
        log(f"{s}: kept {n['kept']:.3f}, index {n['index']:.3f}, halves {n['kept_halves']} {n['index_halves']}")
    log(f"tables exact {checks['tables']['exact']}, reader exact {checks['reader']['exact']}, odors "
        f"{(checks['odors'] or {}).get('exact')}, untouched {untouched['same']}: passes {ok}")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.parse_args(argv)
    rec = run(log=lambda m: print(m, flush=True))
    if not rec['passes']:
        raise SystemExit('a check failed: see ' + rec['file']['path'].replace(OUT_NAME, CHECK_NAME))


if __name__ == '__main__':
    main()

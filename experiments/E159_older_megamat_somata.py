#!/usr/bin/env python3
"""E159, the older megamat soma recordings read held out: the saved settings and the calyx grid's cells at their somata
(experiment_priorities.md, E159; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:17;
approved on Tom's word of 2026-12-03 about 10:14 in hal's terminal, relayed by hal at 10:15: Remy's 14 older megamat
soma flies are released "for a held-out read only, in no loss and no fit"; disco's parts claimed 2026-12-03 10:37: the
stub, part I the inventory, part L the lock, part R the read, the score and the write-up; atlas's part P, the planted
test in these flies' own layout, is experiments/E159_planted_layout.py).

Nothing here is fitted, chosen or gated, and no model is run: every model value is a saved megamat run read again at
the older somata. The older flies' files are only those in the queue's olfsysm checkout,
pyolfsysm/data/from_remy/2024-11-12 (the scope of Tom's word as the entry reads it); other processed files of the same
flies are located by name only. Nothing raw is read.

The parts and the interface (every name below is in this module):
- Part I, the inventory (`--part inventory`): `older_root()`, `older_files()` (every file under it, with its size and
  sha256), `recording_inventory(path)` (one recording's attributes, stimuli with concentrations and trials, cells by
  flag, variables with their dimensions and attributes), `inventory()` (all of it, with the flies given each megamat
  odor, aa first, and the stop rules' findings), `reproduce_corrs()` (the identity: Remy's per-fly correlations on
  megamat's pairs from the files, as the model's loader checks them). It reads no view by odor and no setting.
- The stop rules: `stop_findings(inv)`, the entry's table, each row with what the inventory found.
- Part L, the lock (`--part lock`): `layout(inv)` (read recordings by odors read, given or not, with each recording's
  fly and its numbers of cells and trials; no response), `odors_read(inv)`, `complete_block(layout)`, `splits(flies)`,
  `make_lock()`, `require_lock()`. The layout is written for part P to results/E159_older_megamat_somata/layout.json
  (atlas's form of 2026-12-03 10:38: the odors read and the complete block at the top; per older fly its read
  recordings, each with the odors read that it was given, by abbreviation, and its number of cells), with
  layout.csv beside.
- Part R, the read (`--part read`, `--part score`): `older_population(half=None)` (the older flies' population under
  the reading of record), `read_setting(setting, runs)`, `reads_the_calyx(values_by_split)`, `decides(...)` (rule 2 as
  E158 read it), `two_sets(...)` (E150's agree / oppose / unrelated), `score()`.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part inventory
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part lock    # after the planner's ruling
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part read
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part score
"""
from __future__ import annotations

import argparse
import hashlib
import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E159_older_megamat_somata'
SCRIPT = 'experiments/E159_older_megamat_somata.py'
PLANTED = 'experiments/E159_planted_layout.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E159_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:17'
TOMS_CONDITION = ("Remy's older megamat soma flies (pyolfsysm/data/from_remy/2024-11-12) are released by Tom "
                  "(2026-12-03 about 10:14, in hal's terminal, relayed by hal at 10:15) for a held-out read only, "
                  "in no loss and no fit. They enter no later loss or choice without Tom's word.")

# The entry's conventions, fixed before anything was listed.
MIN_FLIES = 6                 # an odor is read if six or more read flies were given it; and the experiment needs six
MIN_ODORS = 8                 # ... and eight odors that can be read
MIN_RECORDING_ODORS = 5       # a recording is read if it holds five or more odors read
MIN_TRIALS = 2                # ... with two or more trials each
CONC_TOLERANCE = 1.0          # log10 units from megamat's 10^-3, inclusive
MEGAMAT_LOG10_CONC = -3.0
N_SPLITS = 20                 # seeded splits (seed 0) for a class
N_SPLITS_BESIDE = 200
N_RESAMPLES = 1000
SEED = 0


MEGAMAT_ODORS: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', 'aa', 'va', 'B-cit', 'Lin', '6al', 't2h',
                                   '1-8ol', '1-5ol', '1-6ol', 'benz', 'ms')   # pyolfsysm.util.panel2name_order
RESPONSE_FILE = 'respvec/xrds_responses.nc'     # the file pyolfsysm's loader reads
TWIN_FILE = 'respvec/responses.nc'              # the same arrays with the odor names (checked identical)
TI_FILE = 'stim_info/ti.json'
ACQUISITIONS_GLOB = 'acquisitions_*.json'
CONCAT_CORRS = 'xrda_stim_rdm_concat__iscell_good_xid0__correlation.nc'
RESPONSE_VARS = ('peak_amp', 'peak_response', 'bin_response', 'baseline_std', 'baseline_med', 'peak_idx')
WINDOWS = (('baseline', 'baseline_start', 'baseline_end'), ('peakresp', 'peakresp_start', 'peakresp_end'),
           ('resp', 'resp_start', 'resp_end'), ('response', 'response_start', 'response_end'),
           ('stim', 'stim_on', 'stim_off'))


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def results_dir() -> Path:
    """The experiment's folder in the shared directory's results/ (created on first use)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def older_root() -> Path:
    """The older flies' processed files: pyolfsysm's data/from_remy/2024-11-12 in the queue's olfsysm checkout."""
    from pyolfsysm import mb_model
    return Path(mb_model.remy_data_dir) / '2024-11-12'


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def older_files() -> pd.DataFrame:
    """Every file under `older_root()`: relative path, size, sha256 (one row per file)."""
    root = older_root()
    rows = [dict(path=str(f.relative_to(root)), bytes=f.stat().st_size, sha256=_sha256(f))
            for f in sorted(root.rglob('*')) if f.is_file()]
    return pd.DataFrame(rows)


def recording_dirs() -> List[Path]:
    """One folder per recording (<date>__fly<NN>__<thorimage>), sorted."""
    return sorted(p for p in older_root().iterdir() if p.is_dir())


def _stim_name_conc(stim: str) -> Tuple[str, float]:
    from hong2p import olf
    o = olf.parse_odor(str(stim))
    return str(o['name']), float(o['log10_conc'])


def _window_frames(ti: Mapping[str, object]) -> Dict[str, object]:
    """Each window's length in frames (end - start + 1, the files' 1-based closed ranges) and its start relative to
    the trial's, over the trials where the lists are as long as the trial list."""
    out: Dict[str, object] = {}
    n_trials = len(ti.get('trial_start', []))
    for name, a, b in WINDOWS:
        if a in ti and b in ti and len(ti[a]) == len(ti[b]) and len(ti[a]) > 0:
            lo, hi = np.asarray(ti[a], float), np.asarray(ti[b], float)
            lens = sorted(set((hi - lo + 1).astype(int).tolist()))
            out[f'{name}_frames'] = lens
            if len(ti[a]) == n_trials:
                rel = sorted(set((lo - np.asarray(ti['trial_start'], float)).astype(int).tolist()))
                out[f'{name}_start_rel_trial'] = rel
            else:
                out[f'{name}_list_length'] = len(ti[a])
    return out


def _unit_checks(ds) -> Dict[str, float]:
    """How the stored values relate, over all trials and cells of one recording (no view by odor): whether
    peak_response is peak_amp over baseline_std, whether bin_response is peak_response above std_thr, and how many
    baseline SDs are zero."""
    pa, pr, bs, bm, bi = (ds[v].values.astype(float) for v in ('peak_amp', 'peak_response', 'baseline_std',
                                                                'baseline_med', 'bin_response'))
    pos = np.isfinite(bs) & (bs > 0)
    resp = ds['iscell_responder'].values == 1
    thr = float(ds.attrs.get('std_thr', np.nan))
    with np.errstate(all='ignore'):
        q = pr[pos] / (pa[pos] / bs[pos])
        out = dict(
            entries=int(pa.size),
            frac_sd_zero=float(np.mean(~pos)),
            frac_sd_zero_responders=float(np.mean(~pos[:, resp])) if resp.any() else np.nan,
            frac_sd_zero_others=float(np.mean(~pos[:, ~resp])) if (~resp).any() else np.nan,
            cells_sd_zero_every_trial=int((~pos).all(axis=0).sum()),
            responders_sd_zero_every_trial=int((~pos[:, resp]).all(axis=0).sum()) if resp.any() else 0,
            frac_peak_amp_zero=float(np.mean(pa == 0)),
            frac_peak_response_eq_peak_amp=float(np.mean(np.isclose(pr, pa, rtol=1e-9, atol=0))),
            frac_peak_response_eq_amp_over_sd=float(np.mean(np.isclose(q, 1.0, rtol=1e-6))) if pos.any() else np.nan,
            median_peak_response_over_amp_over_sd=float(np.median(q)) if pos.any() else np.nan,
            corr_peak_response_peak_amp=float(np.corrcoef(pr.ravel(), pa.ravel())[0, 1]),
            frac_bin_eq_peak_response_above_std_thr=float(np.mean(bi == (pr > thr))),
            frac_bin_eq_amp_over_sd_above_std_thr=float(np.mean(bi[pos] == (pa[pos] / bs[pos] > thr))) if pos.any() else np.nan,
            median_baseline_std_nonzero=float(np.median(bs[pos])) if pos.any() else np.nan,
            median_baseline_med=float(np.median(bm)),
            median_peak_amp=float(np.median(pa)),
        )
    return out


def recording_inventory(path: Path, acquisitions: Optional[Mapping[str, dict]] = None) -> dict:
    """One recording's processed file: its fly, date and acquisition; its stimuli with concentrations and trials; its
    cells by flag; its variables with dimensions, dtypes and attributes; frames and indicator where the file says."""
    import xarray as xr
    ds = xr.load_dataset(path / RESPONSE_FILE)
    twin = xr.load_dataset(path / TWIN_FILE)
    ti = json.loads((path / TI_FILE).read_text())
    same = all(np.array_equal(ds[v].values, twin[v].values, equal_nan=ds[v].dtype.kind == 'f') for v in RESPONSE_VARS)
    same_stim = np.array_equal(ds['stim'].values.astype(str), twin['stim'].values.astype(str))
    stims = [str(s) for s in ds['stim'].values]
    parsed = [_stim_name_conc(s) for s in stims]
    trials = pd.Series([f'{n} @ {c:g}' for n, c in parsed]).value_counts(sort=False)
    stimuli = []
    for s in dict.fromkeys(f'{n} @ {c:g}' for n, c in parsed):
        n, c = s.split(' @ ')
        stimuli.append(dict(odor=n, log10_conc=float(c), trials=int(trials[s]), megamat=n in MEGAMAT_ODORS))
    resp = ds['iscell_responder'].values
    date, fly, thorimage = str(ds.attrs['date_imaged']), int(ds.attrs['fly_num']), str(ds.attrs['thorimage'])
    acq = (acquisitions or {}).get(f'{date}/{fly}/{thorimage}', {})
    rec = dict(
        recording=path.name, fly=f'{date}/{fly}', date=date, fly_num=fly, thorimage=thorimage,
        attrs={k: (v.item() if hasattr(v, 'item') else v) for k, v in ds.attrs.items()},
        dims={k: int(v) for k, v in ds.sizes.items()},
        variables={v: dict(dims=list(ds[v].dims), dtype=str(ds[v].dtype), attrs=dict(ds[v].attrs)) for v in ds.data_vars},
        coords={c: dict(dims=list(ds[c].dims), dtype=str(ds[c].dtype)) for c in ds.coords},
        twin_identical=bool(same and same_stim),
        n_trials=int(ds.sizes['trials']), n_cells=int(ds.sizes['cells']),
        n_responder_cells=int((resp == 1).sum()), n_other_cells=int((resp != 1).sum()),
        stimuli=stimuli,
        frame_rate=ti.get('fr'), ti_keys=sorted(ti), ti_num_trials=ti.get('num_trials'),
        active_planes=(len(ti['active_planes']) if isinstance(ti.get('active_planes'), list)
                       else ti.get('active_planes')),
        windows=_window_frames(ti),
        indicator=None,          # no file of the recording names it
        acquisition=acq,
        units=_unit_checks(ds),
    )
    return rec


def _acquisitions() -> Dict[str, dict]:
    files = sorted(older_root().glob(ACQUISITIONS_GLOB))
    out: Dict[str, dict] = {}
    for f in files:
        for a in json.loads(f.read_text()):
            out[f"{a['date_imaged']}/{int(a['fly_num'])}/{a['thorimage']}"] = a
    return out


def odor_coverage(recs: Sequence[Mapping[str, object]]) -> pd.DataFrame:
    """Per megamat odor (aa first, then megamat's order): the flies and recordings given it at any concentration,
    within `CONC_TOLERANCE` of 10^-3, and within it with `MIN_TRIALS` or more trials; the concentrations given."""
    rows = []
    order = ('aa',) + tuple(o for o in MEGAMAT_ODORS if o != 'aa')
    for o in order:
        any_f, near_f, near_ok_f, any_r, near_ok_r, concs = set(), set(), set(), 0, 0, set()
        for r in recs:
            for s in r['stimuli']:
                if s['odor'] != o:
                    continue
                concs.add(s['log10_conc'])
                any_f.add(r['fly']); any_r += 1
                if abs(s['log10_conc'] - MEGAMAT_LOG10_CONC) <= CONC_TOLERANCE:
                    near_f.add(r['fly'])
                    if s['trials'] >= MIN_TRIALS:
                        near_ok_f.add(r['fly']); near_ok_r += 1
        rows.append(dict(key=f'odor_{o}', odor=o, flies_any_conc=len(any_f), recordings_any_conc=any_r,
                         flies_within_1=len(near_f), flies_within_1_two_trials=len(near_ok_f),
                         recordings_within_1_two_trials=near_ok_r,
                         concentrations=' '.join(f'{c:g}' for c in sorted(concs)) or '-'))
    return pd.DataFrame(rows)


def other_stimuli(recs: Sequence[Mapping[str, object]]) -> pd.DataFrame:
    """The stimuli outside megamat: listed, never read."""
    rows: Dict[str, dict] = {}
    for r in recs:
        for s in r['stimuli']:
            if s['megamat']:
                continue
            k = f"{s['odor']} @ {s['log10_conc']:g}"
            d = rows.setdefault(k, dict(key=f"other_{s['odor']}_{s['log10_conc']:g}".replace(' ', ''), stimulus=k,
                                        flies=set(), recordings=0))
            d['flies'].add(r['fly']); d['recordings'] += 1
    return pd.DataFrame([dict(v, flies=len(v['flies'])) for v in rows.values()])


def inventory() -> Tuple[dict, pd.DataFrame]:
    """Part I: the files, flies, recordings and stimuli, the flies given each megamat odor (aa first), what exists only
    as raw movies, and the stop rules' findings. Reads no view by odor and no setting."""
    acq = _acquisitions()
    recs = [recording_inventory(p, acq) for p in recording_dirs()]
    files = older_files()
    flies = sorted({r['fly'] for r in recs})
    inv = dict(
        experiment=EXPERIMENT, written=_now(), host=_host(), root=str(older_root()),
        scope=('the files in the queue olfsysm checkout, pyolfsysm/data/from_remy/2024-11-12, only (the entry; other '
               'processed files of the same flies are located by name only and opened only on Tom\'s confirmation)'),
        toms_condition=TOMS_CONDITION,
        n_files=int(len(files)), n_bytes=int(files['bytes'].sum()),
        n_flies=len(flies), flies=flies, n_recordings=len(recs),
        recordings=recs,
        acquisitions_listed=sorted(acq),
        odor_coverage=odor_coverage(recs).to_dict('records'),
        other_stimuli=other_stimuli(recs).to_dict('records'),
        raw_only=('the frames: the files hold, per trial and cell, a peak amplitude, a peak response, a binary '
                  'response, a baseline SD, a baseline median and a peak frame index, and no trace, frame or window '
                  'mean; stim_info/ti.json holds frame and stimulus timing only. Traces exist only upstream (raw '
                  'movies and Remy\'s other processed outputs), which are not read.'),
    )
    return inv, files


def reproduce_corrs() -> pd.DataFrame:
    """The inventory's identity: Remy's per-fly correlations on megamat's pairs reproduced from the files, against her
    concatenated correlation file, as pyolfsysm's loader (`_remy_megamat_flymean_kc_corrs`) checks them, for the older
    flies only (the loader's own call also opens the four 2022 flies' megamat17 files, which this checkout does not
    hold): per recording the trial mean of peak_amp over the cells flagged as responders, Pearson correlations between
    megamat odors across those cells, averaged over the fly's recordings. One row per fly: the pairs compared and the
    largest absolute difference."""
    import xarray as xr
    from hong2p import olf
    from pyolfsysm import mb_model as M
    per_rec = []
    for path in recording_dirs():
        ds = xr.load_dataset(path / RESPONSE_FILE)
        ds = ds.sel(cells=ds['iscell_responder'] == 1)
        mean = ds['peak_amp'].groupby('stim').mean(dim='trials').to_pandas().T.reset_index(drop=True)
        odors = [olf.parse_odor(x) for x in mean.columns]
        mean.columns = [olf.format_odor(o, cast_int_concs=True) for o in odors]
        mean = mean.loc[:, [o['name'] in MEGAMAT_ODORS for o in odors]]
        mean.columns.name = 'odor1'
        fly = f"{ds.attrs['date_imaged']}/{int(ds.attrs['fly_num'])}"
        per_rec.append((fly, M.corr_triangular(mean.corr())))
    recs = pd.DataFrame([c for _, c in per_rec], index=pd.Index([f for f, _ in per_rec], name='datefly'))
    fly_corrs = recs.groupby(level='datefly', sort=False).mean()
    da = xr.load_dataarray(older_root() / CONCAT_CORRS)
    da = da.set_index({'acq': list(M.remy_fly_cols) + ['thorimage_name']})
    meta = da.coords['acq'].to_index().to_frame(index=False)
    datefly = meta[list(M.remy_fly_cols)].astype(str).agg('/'.join, axis=1)
    da = da.assign_coords({'datefly': ('acq', datefly)}).set_index({'acq': 'datefly'})
    rows = []
    for fly in fly_corrs.index:
        mine = fly_corrs.loc[fly].dropna()
        m = da.sel(acq=fly).to_pandas()
        names = [olf.format_odor(olf.parse_odor(x), cast_int_concs=True) for x in m.index]
        m.index, m.columns = names, names
        m.index.name = m.columns.name = 'odor'
        theirs = M.corr_triangular(1 - m, ordered_pairs=mine.index).dropna()
        common = mine.index.intersection(theirs.index)
        diff = (mine.loc[common] - theirs.loc[common]).abs()
        rows.append(dict(key=f"corr_{fly.replace('/', '_').replace('-', '_')}", fly=fly, pairs_mine=int(len(mine)),
                         pairs_remy=int(len(theirs)), pairs_compared=int(len(common)),
                         max_abs_diff=float(diff.max()) if len(diff) else np.nan))
    return pd.DataFrame(rows)


def stop_findings(inv: Mapping[str, object]) -> pd.DataFrame:
    """The entry's stop rules, one row each: what the inventory found and what follows (outcome (z), a reading by the
    peak, strength and sharing without breadth, an odor named or left out, or a question for viki's planner). Where
    the entry does not settle a finding, the row says so and nothing follows until viki's planner rules."""
    recs = inv['recordings']
    u = pd.DataFrame([dict(recording=r['recording'], **r['units']) for r in recs])
    sd_zero_recs = int((u['frac_sd_zero'] > 0).sum())
    cov = pd.DataFrame(inv['odor_coverage'])
    n_odors6 = int((cov['flies_within_1_two_trials'] >= MIN_FLIES).sum())
    rows = [
        dict(key='stop_sd', rule='no SD of a cell\'s own pre-odor frames in the processed files',
             found=(f'a baseline_std per trial and cell in all {len(recs)} recordings, over the file\'s baseline frames; '
                    f'zero for some entries in {sd_zero_recs} of them (up to {u["frac_sd_zero"].max():.2f} of a '
                    f'recording\'s entries, mostly cells that Remy did not flag as responders)'),
             follows='not settled by the entry: whether a zero SD is a cell\'s own pre-odor SD (for viki\'s planner)'),
        dict(key='stop_window_mean', rule='a window mean and a baseline SD',
             found='no window mean and no frames in the processed files', follows='does not apply'),
        dict(key='stop_peak', rule='a peak and a baseline SD, and no window mean',
             found=('peak_amp and peak_response per trial and cell; peak_response is not peak_amp over baseline_std '
                    f'(it equals it on at most {u["frac_peak_response_eq_amp_over_sd"].max():.3f} of a recording\'s '
                    'entries) and follows peak_amp (median correlation '
                    f'{u["corr_peak_response_peak_amp"].median():.3f}); no file defines either'),
             follows='the reading by the peak applies, if the units are ruled; its definition is not in the files'),
        dict(key='stop_responders', rule='only the cells that Remy flagged as responders',
             found=(f'every cell is held, flagged or not: {sum(r["n_cells"] for r in recs)} cells, '
                    f'{sum(r["n_responder_cells"] for r in recs)} flagged as responders'),
             follows='does not apply; breadth can be read if the units are ruled'),
        dict(key='stop_flies_odors', rule='fewer than six flies or eight odors that can be read',
             found=(f'{inv["n_flies"]} flies, {inv["n_recordings"]} recordings; {n_odors6} megamat odors given to six '
                    'or more flies within 1 log10 unit of 10^-3 with two or more trials (before the recording rule)'),
             follows='passes before the recording rule' if (inv['n_flies'] >= MIN_FLIES and n_odors6 >= MIN_ODORS)
             else 'outcome (z)'),
        dict(key='stop_conc', rule='an odor not at 10^-3',
             found=('; '.join(f"{r['odor']} at {r['concentrations']}" for r in inv['odor_coverage']
                              if r['concentrations'] not in ('-', '-3')) or 'none'),
             follows='read within 1 log10 unit and named; left out beyond it'),
        dict(key='stop_raw', rule='something that exists only as raw movies',
             found='the frames and traces (no window mean can be formed from the processed files)',
             follows='that part ends; nothing raw is read'),
    ]
    return pd.DataFrame(rows)


def write_inventory() -> dict:
    """Runs part I and writes its files to results/E159_older_megamat_somata/: inventory.json, inventory_files.csv,
    inventory_recordings.csv, inventory_units.csv, inventory_odors.csv, inventory_other_stimuli.csv,
    inventory_corrs.csv, stop_findings.csv, README.md (Tom's condition) and provenance_inventory.json."""
    t0 = time.time()
    d = results_dir()
    inv, files = inventory()
    files.to_csv(d / 'inventory_files.csv', index=False)
    recs = inv['recordings']
    pd.DataFrame([dict(key=f"rec_{r['recording']}".replace('-', '_'), recording=r['recording'], fly=r['fly'],
                       thorimage=r['thorimage'], trials=r['n_trials'], cells=r['n_cells'],
                       responder_cells=r['n_responder_cells'], stimuli=len(r['stimuli']),
                       megamat_stimuli=sum(s['megamat'] for s in r['stimuli']),
                       frame_rate=r['frame_rate'], active_planes=r['active_planes'],
                       windows=json.dumps(r['windows']), movie_type=r['acquisition'].get('movie_type'),
                       imaging_type=r['acquisition'].get('imaging_type'),
                       bad_trials=json.dumps(r['acquisition'].get('bad_trials')), twin_identical=r['twin_identical'],
                       attrs=json.dumps(r['attrs']))
                  for r in recs]).to_csv(d / 'inventory_recordings.csv', index=False)
    pd.DataFrame([dict(key=f"units_{r['recording']}".replace('-', '_'), recording=r['recording'], **r['units'])
                  for r in recs]).to_csv(d / 'inventory_units.csv', index=False)
    pd.DataFrame(inv['odor_coverage']).to_csv(d / 'inventory_odors.csv', index=False)
    pd.DataFrame(inv['other_stimuli']).to_csv(d / 'inventory_other_stimuli.csv', index=False)
    corrs = reproduce_corrs()
    worst = float(corrs['max_abs_diff'].max())
    inv['identity_corrs'] = dict(passed=bool(worst <= 1e-6 and (corrs['pairs_compared'] == corrs['pairs_mine']).all()),
                                 max_abs_diff=worst, flies=int(len(corrs)),
                                 pairs_compared=int(corrs['pairs_compared'].sum()))
    corrs.to_csv(d / 'inventory_corrs.csv', index=False)
    stops = stop_findings(inv)
    stops.to_csv(d / 'stop_findings.csv', index=False)
    inv['stop_findings'] = stops.to_dict('records')
    (d / 'inventory.json').write_text(json.dumps(inv, indent=1, default=str))
    (d / 'README.md').write_text(
        f'# {EXPERIMENT}\n\nThe older megamat soma recordings read held out (E159; experiment_priorities.md).\n\n'
        f'**Condition:** {TOMS_CONDITION}\n\nNo other lock names these flies. Files here are written by '
        f'{SCRIPT} (parts I, L and R) and {PLANTED} (part P).\n')
    prov = dict(experiment=EXPERIMENT, part='inventory', script=SCRIPT, host=_host(), written=_now(),
                seconds=round(time.time() - t0, 1), root=str(older_root()), **H.code_commits())
    (d / 'provenance_inventory.json').write_text(json.dumps(prov, indent=1, default=str))
    return inv


def _near(conc: float) -> bool:
    return abs(float(conc) - MEGAMAT_LOG10_CONC) <= CONC_TOLERANCE + 1e-9


def _given(rec: Mapping[str, object]) -> Dict[str, int]:
    """A recording's megamat odors within `CONC_TOLERANCE` of 10^-3, with their trials (the largest if one is given
    at two concentrations in range)."""
    out: Dict[str, int] = {}
    for s in rec['stimuli']:
        if s['odor'] in MEGAMAT_ODORS and _near(s['log10_conc']):
            out[s['odor']] = max(out.get(s['odor'], 0), int(s['trials']))
    return out


def read_recordings(inv: Mapping[str, object], recordings: Optional[Sequence[str]] = None
                    ) -> Tuple[Tuple[str, ...], Tuple[str, ...]]:
    """(the recordings read, the odors read), at the fixed point of the entry's two rules: an odor is read if
    `MIN_FLIES` or more flies with a read recording were given it (within `CONC_TOLERANCE` of 10^-3, with `MIN_TRIALS`
    or more trials); a recording is read if it holds `MIN_RECORDING_ODORS` or more odors read with `MIN_TRIALS` or more
    trials each. Starts from every recording (or `recordings`, those a ruling admits) and drops until neither set
    changes. Odors in megamat's order."""
    recs = [r for r in inv['recordings'] if recordings is None or r['recording'] in set(recordings)]
    cur = {r['recording'] for r in recs}
    while True:
        flies_given: Dict[str, set] = {}
        for r in recs:
            if r['recording'] in cur:
                for o, n in _given(r).items():
                    if n >= MIN_TRIALS:
                        flies_given.setdefault(o, set()).add(r['fly'])
        odors = {o for o, f in flies_given.items() if len(f) >= MIN_FLIES}
        new = {r['recording'] for r in recs if r['recording'] in cur
               and sum(1 for o, n in _given(r).items() if o in odors and n >= MIN_TRIALS) >= MIN_RECORDING_ODORS}
        if new == cur:
            break
        cur = new
    return (tuple(r['recording'] for r in recs if r['recording'] in cur),
            tuple(o for o in MEGAMAT_ODORS if o in odors))


def odors_read(inv: Mapping[str, object], recordings: Optional[Sequence[str]] = None) -> Tuple[str, ...]:
    """Megamat's odors that `MIN_FLIES` or more read flies were given, within `CONC_TOLERANCE` of 10^-3."""
    return read_recordings(inv, recordings)[1]


def layout(inv: Mapping[str, object], recordings: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The table of read recordings by odors read (given or not), with each recording's fly and its numbers of cells
    and trials. It holds no response. One row per read recording: key, fly, recording, cells, responder_cells, trials,
    and one 0 / 1 column per odor read (given with `MIN_TRIALS` or more trials). Written for part P as layout.json
    (atlas's form) and layout.csv."""
    recs_read, odors = read_recordings(inv, recordings)
    rows = []
    for r in inv['recordings']:
        if r['recording'] not in recs_read:
            continue
        g = _given(r)
        row = dict(key=f"rec_{r['recording']}".replace('-', '_'), fly=r['fly'], recording=r['recording'],
                   cells=int(r['n_cells']), responder_cells=int(r['n_responder_cells']), trials=int(r['n_trials']))
        row.update({o: int(g.get(o, 0) >= MIN_TRIALS) for o in odors})
        rows.append(row)
    return pd.DataFrame(rows)


def _fly_odor_sets(lay: pd.DataFrame, odors: Sequence[str]) -> Dict[str, List[frozenset]]:
    out: Dict[str, List[frozenset]] = {}
    for _, r in lay.iterrows():
        out.setdefault(r['fly'], []).append(frozenset(o for o in odors if int(r[o]) == 1))
    return out


def complete_block(lay: pd.DataFrame, min_flies: int = MIN_FLIES, min_odors: int = MIN_ODORS
                   ) -> Tuple[Tuple[str, ...], Tuple[str, ...]]:
    """The complete block (flies, odors): every fly given every odor in one recording; among blocks of `min_flies` or
    more flies and `min_odors` or more odors, the one with the most entries (flies times odors), then the most flies,
    then the first odor set in megamat's order. From the layout alone. ((), ()) if there is none."""
    import itertools
    odors = [c for c in lay.columns if c in MEGAMAT_ODORS]
    sets = _fly_odor_sets(lay, odors)
    best: Optional[Tuple[int, int, Tuple[str, ...], Tuple[str, ...]]] = None
    for k in range(len(odors), min_odors - 1, -1):
        for combo in itertools.combinations(odors, k):
            need = frozenset(combo)
            flies = tuple(sorted(f for f, ss in sets.items() if any(need <= s for s in ss)))
            if len(flies) < min_flies:
                continue
            cand = (len(flies) * k, len(flies), combo, flies)
            if best is None or cand[:2] > best[:2]:
                best = cand
    if best is None:
        return (), ()
    return best[3], best[2]


def splits(flies: Sequence[str], n: int = N_SPLITS, seed: int = SEED) -> List[Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    """Seeded halvings of the older flies, the fly the unit: hal's `split_halves(len(flies), n, seed)` (as E150's
    seeded halves), as tuples of fly names."""
    from kcq import population_fit as PF
    flies = list(flies)
    return [(tuple(flies[int(i)] for i in sorted(a)), tuple(flies[int(i)] for i in sorted(b)))
            for a, b in PF.split_halves(len(flies), n, seed)]


def layout_json(inv: Mapping[str, object], recordings: Optional[Sequence[str]] = None) -> dict:
    """atlas's form (2026-12-03 10:38): the odors read and the complete block at the top; per older fly its read
    recordings, each with the odors read that it was given (abbreviations) and its number of cells."""
    lay = layout(inv, recordings)
    odors = [c for c in lay.columns if c in MEGAMAT_ODORS]
    bf, bo = complete_block(lay)
    flies: Dict[str, List[dict]] = {}
    for _, r in lay.iterrows():
        flies.setdefault(r['fly'], []).append(dict(recording=r['recording'], cells=int(r['cells']),
                                                   odors=[o for o in odors if int(r[o]) == 1]))
    return dict(odors_read=odors, complete_block=dict(flies=list(bf), odors=list(bo)), flies=flies)


# viki's planner's ruling of 2026-12-03 10:57 (notes/E159_rulings.md; a Fable subagent, claude-fable-5-2, spawned from
# viki 10:46), made before any response of the older flies was read by odor: outcome (z).
RULING_NOTE = 'notes/E159_rulings.md'
RULING_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:46'
NOT_RULED = ('2019-03-06__fly04___003',)       # zero SD on 0.011 of its entries; with it five flies, so no change


def units_group(row: Mapping[str, object]) -> str:
    """The ruling's three groups of recordings: 'noise SD' (a positive baseline SD on every entry: read as a noise SD),
    'zeroed' (zero on 0.20 to 0.71 of the entries, the non-zero median at 1.1e-4 or less: not read), 'not ruled'."""
    if row['recording'] in NOT_RULED:
        return 'not ruled'
    return 'noise SD' if float(row['frac_sd_zero']) == 0 else 'zeroed'


def units_detail() -> pd.DataFrame:
    """Per recording, pooled over stimuli and cells and reading no odor: the ruling's group, the attributes, the frame
    windows, the zero SDs (all entries, with a non-zero amplitude, cells zero on every trial) and the 5th, 50th and
    95th percentiles of the non-zero baseline SD (all cells, Remy's flagged cells, the others), the median baseline and
    amplitude."""
    import xarray as xr
    rows = []
    for path in recording_dirs():
        ds = xr.load_dataset(path / RESPONSE_FILE)
        ti = json.loads((path / TI_FILE).read_text())
        bs, pa, bm = (ds[v].values.astype(float) for v in ('baseline_std', 'peak_amp', 'baseline_med'))
        flag = ds['iscell_responder'].values == 1
        pos = np.isfinite(bs) & (bs > 0)

        def q(x):
            return np.quantile(x, [0.05, 0.5, 0.95]) if x.size else np.full(3, np.nan)
        qa, qf, qo = q(bs[pos]), q(bs[:, flag][pos[:, flag]]), q(bs[:, ~flag][pos[:, ~flag]])
        w = _window_frames(ti)
        row = dict(key=f"units_{path.name}".replace('-', '_'), recording=path.name,
                   fly=f"{ds.attrs['date_imaged']}/{int(ds.attrs['fly_num'])}",
                   std_thr=int(ds.attrs['std_thr']), thr=float(ds.attrs['thr']), max_k=int(ds.attrs['max_k']),
                   frame_rate=ti.get('fr'), baseline_frames=' '.join(map(str, w.get('baseline_frames', []))),
                   peak_frames=' '.join(map(str, w.get('peakresp_frames', []))),
                   cells=int(ds.sizes['cells']), flagged_cells=int(flag.sum()),
                   frac_sd_zero=float(np.mean(~pos)), frac_sd_zero_amp_nonzero=float(np.mean(~pos & (pa != 0))),
                   cells_sd_zero_every_trial=int((~pos).all(axis=0).sum()),
                   sd_p05=qa[0], sd_p50=qa[1], sd_p95=qa[2], sd_flagged_p05=qf[0], sd_flagged_p50=qf[1],
                   sd_flagged_p95=qf[2], sd_others_p05=qo[0], sd_others_p50=qo[1], sd_others_p95=qo[2],
                   median_baseline_med=float(np.median(bm)), median_peak_amp=float(np.median(pa)))
        row['group'] = units_group(row)
        rows.append(row)
    return pd.DataFrame(rows)


def fly_odors(inv: Mapping[str, object], units: pd.DataFrame) -> pd.DataFrame:
    """Per fly, from the stimulus lists: its recordings, cells, the ruling's group(s) and the megamat odors given
    within 1 log10 unit of 10^-3 with two or more trials, in megamat's order."""
    grp = dict(zip(units['recording'], units['group']))
    rows = []
    for fly in inv['flies']:
        recs = [r for r in inv['recordings'] if r['fly'] == fly]
        given = {o for r in recs for o, n in _given(r).items() if n >= MIN_TRIALS}
        rows.append(dict(key=f"fly_{fly.replace('/', '_').replace('-', '_')}", fly=fly, recordings=len(recs),
                         cells=sum(int(r['n_cells']) for r in recs),
                         group=' / '.join(sorted({grp[r['recording']] for r in recs})),
                         megamat_odors=len(given), odors=' '.join(o for o in MEGAMAT_ODORS if o in given),
                         missing=' '.join(o for o in MEGAMAT_ODORS if o not in given)))
    return pd.DataFrame(rows)


def write_units() -> None:
    """The write-up's tables of the units and the flies' odors: inventory_units_detail.csv, inventory_fly_odors.csv and
    the layout as a description (layout_description.json: the recordings and odors read, the largest blocks, the
    recordings given each odor, the odors given in every recording), with provenance_units.json."""
    t0 = time.time()
    d = results_dir()
    inv = json.loads((d / 'inventory.json').read_text())
    units = units_detail()
    units.to_csv(d / 'inventory_units_detail.csv', index=False)
    fly_odors(inv, units).to_csv(d / 'inventory_fly_odors.csv', index=False)
    lay = layout(inv)
    odors = [c for c in lay.columns if c in MEGAMAT_ODORS]
    blocks = {}
    for mf, mo in ((MIN_FLIES, MIN_ODORS), (MIN_FLIES, 1), (2, MIN_ODORS)):
        bf, bo = complete_block(lay, min_flies=mf, min_odors=mo)
        blocks[f'{mf}_flies_{mo}_odors'] = dict(flies=list(bf), odors=list(bo))
    noise = units.loc[units['group'] == 'noise SD', 'recording'].tolist()
    desc = dict(recordings_read=lay['recording'].tolist(), odors_read=odors, blocks=blocks,
                recordings_given=dict((o, int(lay[o].sum())) for o in odors),
                odors_in_every_recording=[o for o in odors if bool(lay[o].all())],
                noise_sd_recordings=noise, noise_sd_read=list(map(list, read_recordings(inv, noise))),
                ruling=RULING_NOTE, planner=RULING_PLANNER)
    (d / 'layout_description.json').write_text(json.dumps(desc, indent=1))
    prov = dict(experiment=EXPERIMENT, part='units', script=SCRIPT, host=_host(), written=_now(),
                seconds=round(time.time() - t0, 1), **H.code_commits())
    (d / 'provenance_units.json').write_text(json.dumps(prov, indent=1, default=str))


def make_lock() -> dict:
    """Part L: writes the lock (files, flies, recordings, layout, odors read, complete block, units, criterion, splits,
    seeds, settings, classes, the identities and a prediction per class) to results/ and experiments/E159_lock.json."""
    raise NotImplementedError


def require_lock() -> dict:
    """The committed lock, byte-identical in results/ and in experiments/E159_lock.json; refuses otherwise."""
    raise NotImplementedError


def older_population(half: Optional[Sequence[str]] = None):
    """The older flies' population under the reading of record (or one half, by its own reading)."""
    raise NotImplementedError


def read_setting(setting: str, runs: Mapping[str, object]) -> pd.DataFrame:
    """A saved megamat setting's runs read again at the older somata, against all the older flies and both halves of
    every split, each half by its own reading."""
    raise NotImplementedError


def reads_the_calyx(values_by_split: Mapping[str, pd.DataFrame]) -> dict:
    """The class "reads the calyx": two halves order the eight cells at the additive term 1000 alike, at 0.8 or more at
    the median split and 0.5 or more at the least, on S and on T."""
    raise NotImplementedError


def decides(values_by_split: Mapping[str, pd.DataFrame]) -> dict:
    """Rule 2 as E158 read it, over the 20 held cells."""
    raise NotImplementedError


def two_sets(order_a: pd.Series, order_b: pd.Series) -> dict:
    """E150's agree / oppose / unrelated between the two sets' orders over the eight cells, on joint resamples."""
    raise NotImplementedError


def score() -> dict:
    """The outcome, (z), (d), (c), (b), (a), with (e) to (m) beside. Nothing is chosen, gated or classed of record."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('inventory', 'units', 'lock', 'read', 'score'))
    args = ap.parse_args(argv)
    if args.part == 'units':
        write_units()
        return
    if args.part == 'inventory':
        inv = write_inventory()
        print(json.dumps(dict(flies=inv['n_flies'], recordings=inv['n_recordings'],
                              identity=inv['identity_corrs']), indent=1))
        return
    raise NotImplementedError(args.part)


if __name__ == '__main__':
    main()

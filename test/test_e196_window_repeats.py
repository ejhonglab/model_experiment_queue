"""Tests of experiments/E196_window_repeats.py (E196's per-repeat windows, saved for E205) on planted recordings and
tables: the file's rows and columns, its trial means against E196's window tables, E196's reader on it against
windows.json, the checks catching a changed entry, and the refusals (E196's lock, a dirty checkout). No trace, no
shared data and no saved run is read."""
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E196_input_pulse_windows as M
from experiments import E196_window_repeats as R


def _planted(tmp_path, monkeypatch):
    """E196's step 1 on planted recordings (as test_e196_input_pulse_windows's end-to-end test plants them): six ORN
    and five dendrite flies, one recording each, 17 odors x 3 repeats at random phases of a 1.662 s volume, every
    response keeping 0.7 of its level from the third volume on; E196's part_windows run on them. Returns the results
    folder and the windows folder."""
    rng = np.random.default_rng(0)
    fp, planes = 0.16622, 9
    volume = (planes + 1) * fp
    odors_all = [f'o{j}' for j in range(17)]
    n_vol = 12 * 51 + 20
    vt = np.arange(n_vol) * volume
    pt = M.plane_sample_times(vt, fp, planes, 1)
    rois = [f'g{z}' for z in range(planes)]
    bounding, on, odors = [], [], []
    for i, o in enumerate(np.repeat(odors_all, 3)):
        s0 = 12 * i
        on.append(vt[s0 + 4] + rng.uniform(0, volume) - volume / 2)
        bounding.append((s0, s0 + 4, s0 + 10))
        odors.append(o)
    trials = pd.DataFrame(dict(trial=range(len(bounding)), start=[b[0] for b in bounding],
                               first_odor=[b[1] for b in bounding], end=[b[2] for b in bounding], odor=odors))
    rz = pd.DataFrame(dict(roi=rois, z=range(planes), row_centroid=np.nan, n_rows=128))
    flies = {s: [f'{s[:3]}{i}/1' for i in range(M.MIN_READABLE_FLIES[s])] for s in M.STAGES}
    # one fly's loader table lacks a glomerulus the recording holds and names one it does not: the file holds the
    # loader's glomeruli that the recording holds
    units = {f: rois for st in M.STAGES for f in flies[st]}
    units[flies['orn'][0]] = sorted(rois[1:] + ['gX'])
    inv, traces = [], {}
    for st in M.STAGES:
        for f in flies[st]:
            inv.append(M.sample_rows(f, st, 'r', trials, on, [2.995] * len(trials), pt, fp, rz))
            F = np.full((n_vol, planes), 100.0)
            amp = rng.lognormal(0, 1, (len(odors_all), planes))
            for (s0, o, e), od in zip(bounding, odors):
                for k, v in enumerate(range(o, e + 1)):
                    F[v] = 100.0 + 5 * amp[odors_all.index(od)] * (1.0 if k < 2 else 0.7)
            traces[f] = F + rng.normal(0, 0.5, F.shape)
    res = tmp_path / 'res'
    res.mkdir()
    pd.concat(inv, ignore_index=True).to_csv(res / 'inventory_samples.csv', index=False)
    lock = dict(status='locked', traces_allowed=dict(allowed=True))
    lock['sha256'] = M.lock_sha(lock)
    orig = M.require_traces_allowed
    monkeypatch.setattr(M, 'require_traces_allowed', lambda lk=None: orig(lock))
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setattr(M.H, 'shared_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_flies', lambda stage, column=None, identity=None: flies[stage])
    monkeypatch.setattr(M, 'recordings', lambda fly: ['r'])
    monkeypatch.setattr(M, 'analysis_dir', lambda fly, rec: tmp_path)
    monkeypatch.setattr(M, 'raw_dir', lambda fly, rec=None: tmp_path)
    monkeypatch.setattr(M, 'load_trace', lambda fly, rec, lk: pd.DataFrame(traces[fly], columns=rois))
    monkeypatch.setattr(M, 'cached_trials', lambda ad: trials)
    monkeypatch.setattr(M, 'cached_bounding', lambda ad: bounding)
    monkeypatch.setattr(M, 'recording_timing', lambda fly, rec: dict(
        volume_times=list(vt), frame_period_s=fp, valve=dict(onset_s=on, open_s=[2.995] * len(trials))))
    monkeypatch.setattr(M, 'acquisition', lambda path: dict(planes=planes, flyback=1))
    monkeypatch.setattr(M, 'recording_rois', lambda ad: rz[['roi', 'z']])
    monkeypatch.setattr(M, 'loader_units', lambda stage: {f: units[f] for f in flies[stage]})
    monkeypatch.setattr(M, '_D', lambda: types.SimpleNamespace(MEGAMAT_ODORS=odors_all))
    monkeypatch.setattr(R.H, 'code_commits', lambda: dict(queue_commit='abc', queue_dirty=False))
    M.part_windows(log=lambda m: None)
    return res, tmp_path / 'data' / M.WINDOWS_DATA


def test_window_repeats_return_e196s_tables_and_reader_on_planted_recordings(tmp_path, monkeypatch):
    res, wd = _planted(tmp_path, monkeypatch)
    rec = R.run(log=lambda m: None)
    assert rec['passes'] and rec['provenance']['code_commits']['queue_dirty'] is False
    c = rec['checks']
    assert c['rows']['one_row_per_key'] and c['rows']['unread_all_empty']
    assert c['tables']['exact'] and c['tables']['row_order_same'] and c['tables']['tolerance'] == 0.0
    assert c['tables']['rows_file'] == c['tables']['rows_tables'] > 0
    assert c['reader']['exact'] and c['odors']['exact'] and rec['untouched']['same']
    assert rec['default_parser']['tables_exact'] is not None
    for s in M.STAGES:
        n = c['reader']['stages'][s]
        assert n['named_file'] == n['named_saved'] and np.isfinite(n['named_file']['index'])
    # the file: E196's long rows, one per fly, unit, odor and repeat, the unread rows empty
    rows = R.read_exact(wd / R.OUT_NAME)
    assert list(rows.columns) == list(R.REPEAT_COLUMNS)
    assert len(rows) == rec['file']['rows'] == sum(c['rows']['by_stage'].values())
    assert set(rows.stage) == set(M.STAGES) and set(rows.repeat) == {0, 1, 2}
    unread = ~(rows.repeat_read & rows.pair_read)
    assert unread.any() and rows.loc[unread, list(R.MEAN_COLUMNS)].isna().all().all()
    # the fly whose loader lacks g0 and names gX holds neither
    assert set(rows[rows.fly == 'orn0/1'].unit) == {f'g{z}' for z in range(1, 9)}
    # the record beside the file
    saved = json.loads((wd / R.CHECK_NAME).read_text())
    assert saved['passes'] and saved['file']['columns'] == list(R.REPEAT_COLUMNS)
    assert set(saved['columns']) == set(R.REPEAT_COLUMNS)


def test_checks_catch_a_changed_entry(tmp_path, monkeypatch):
    res, wd = _planted(tmp_path, monkeypatch)
    R.run(log=lambda m: None)
    rows = R.read_exact(wd / R.OUT_NAME)
    tables = R.read_exact(wd / R.TABLES_NAME)
    saved = json.loads((res / 'windows.json').read_text())['stages']
    odors = [f'o{j}' for j in range(17)]
    i = rows.index[rows.repeat_read & rows.pair_read & (rows.stage == 'pn_dendrite')][0]
    moved = rows.copy()
    moved.loc[i, 'early'] = moved.loc[i, 'early'] + 1e-12
    t = R.compare_tables(R.trial_means(moved), tables)
    assert not t['passes'] and t['columns']['early']['differ'] == 1
    assert 0 < t['columns']['early']['max_abs_diff'] < 1e-11
    assert t['columns']['late']['differ'] == 0
    # an entry emptied changes its pair's count of read repeats
    gone = rows.copy()
    gone.loc[i, ['early', 'late']] = np.nan
    t = R.compare_tables(R.trial_means(gone), tables)
    assert not t['passes'] and t['columns']['repeats_read']['differ'] == 1
    # a pair left out of the file
    t = R.compare_tables(R.trial_means(rows.drop(index=rows.index[(rows.fly == rows.fly[i]) & (rows.unit == rows.unit[i])
                                                               & (rows.odor == rows.odor[i])])), tables)
    assert t['only_in_tables'] == 1 and not t['passes']
    # windows.json's responders kept changed by one ulp
    changed = json.loads(json.dumps(saved))
    v = changed['pn_dendrite']['kept']['late_over_early']
    changed['pn_dendrite']['kept']['late_over_early'] = float(np.nextafter(v, 2.0))
    mine = R.reader_on(rows, odors)
    r = R.compare_reader(mine, changed)
    assert not r['exact'] and r['stages']['orn']['exact']
    d = r['stages']['pn_dendrite']['keys']['kept']['differ']
    assert [x['path'] for x in d] == ['kept.late_over_early'] and 0 < d[0]['abs_diff'] < 1e-15
    assert R.compare_reader(mine, saved)['exact']


def test_trial_means_are_part_windows_aggregation():
    rows = pd.DataFrame(dict(
        stage='orn', fly='f/1', unit=['a'] * 3 + ['b'] * 3, odor='o', repeat=[0, 1, 2] * 2, recording='r',
        trial=range(6), early_dff=[0.1, 0.3, np.nan, np.nan, np.nan, np.nan],
        late_dff=[0.2, 0.4, np.nan, np.nan, np.nan, np.nan], early=[1.0, 3.0, np.nan, np.nan, np.nan, np.nan],
        late=[2.0, 4.0, np.nan] + [np.nan] * 3, t_early=[0.9, 1.0, np.nan] + [np.nan] * 3,
        t_late=[2.2, 2.4, np.nan] + [np.nan] * 3, repeat_read=[True, True, False, True, False, False],
        pair_read=[True] * 3 + [False] * 3))
    m = R.trial_means(rows).set_index('unit')
    assert m.loc['a', 'early'] == 2.0 and m.loc['a', 'repeats_read'] == 2 and bool(m.loc['a', 'pair_read'])
    assert m.loc['a', 't_late'] == pytest.approx(2.3)
    assert np.isnan(m.loc['b', 'early']) and m.loc['b', 'repeats_read'] == 0 and not bool(m.loc['b', 'pair_read'])
    w = R.rebuild_windows(rows, ['o', 'p'])
    assert w['f/1']['early'].shape == (3, 2, 2) and list(w['f/1']['rois']) == ['a', 'b']
    assert w['f/1']['early'][1, 0, 0] == 3.0 and np.isnan(w['f/1']['early'][:, :, 1]).all()


def test_refused_before_e196s_lock_and_on_a_dirty_checkout(tmp_path, monkeypatch):
    lock = tmp_path / 'E196_lock.json'
    lock.write_text(json.dumps(dict(status='draft (skeleton)')))
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    monkeypatch.setitem(M.DIRS, 'data', tmp_path / 'data')
    read = []
    monkeypatch.setattr(M, 'stage_windows', lambda *a, **k: read.append(a))
    monkeypatch.setattr(R.H, 'code_commits', lambda: dict(queue_commit='abc', queue_dirty=False))
    with pytest.raises(M.TracesNotAllowed):
        R.run(log=lambda m: None)
    monkeypatch.setattr(R.H, 'code_commits', lambda: dict(queue_commit='abc', queue_dirty=True))
    with pytest.raises(RuntimeError, match='uncommitted'):
        R.run(log=lambda m: None)
    assert not read and not (tmp_path / 'data').exists()

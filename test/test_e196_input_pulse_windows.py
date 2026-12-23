"""Tests of experiments/E196_input_pulse_windows.py (E196, the megamat ORN terminals and PN dendrites over the pulse)
on synthetic timings, traces and tables: the planes' sample times, the samples inside the pulse, "readable" (strict and
per pair), amendment a1's windows, pair rule, flies and coverage, the lab's window and the identity's tiers, the gate on
the traces, the early and late samples and their noise unit, the pooled course and the rise guard, planted forms through
the samples' own times, the classes and the letter under a1, step 2's reads, the lab's input path, combined runs and
classes, the lock's draft and final form, and the write-up's tables and the archive's parameters on planted saved
reads. No trace, no shared data and no saved run is read."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E196_input_pulse_windows as M


# ---------------------------------------------------------------------------
# step 0: sample times and "readable"

def test_plane_sample_times_center_on_the_volume_time():
    vt = np.array([10.0, 11.5])
    pt = M.plane_sample_times(vt, 0.16622, 8, 1)
    assert pt.shape == (2, 8)
    # the volume's time is the mean of its non-flyback frames' times
    assert np.allclose(pt.mean(axis=1), vt)
    assert np.allclose(np.diff(pt[0]), 0.16622)
    assert pt[0, 0] == pytest.approx(10.0 - 3.5 * 0.16622)


def _timing(volume_s, n_vol, planes, frame_s, onsets, open_s=3.0, start=0.0):
    vt = start + np.arange(n_vol) * volume_s
    pt = M.plane_sample_times(vt, frame_s, planes, 1)
    return vt, pt, list(onsets), [open_s] * len(onsets)


def _trials(bounding, odors):
    return pd.DataFrame(dict(trial=range(len(bounding)), start=[b[0] for b in bounding],
                             first_odor=[b[1] for b in bounding], end=[b[2] for b in bounding], odor=odors))


def test_sample_rows_two_in_pulse_at_one_and_a_half_seconds():
    # 8 planes and a flyback at 6 frames a second: a volume of 1.5 s; the onset anywhere in the volume
    fp, planes = 1 / 6, 8
    volume = (planes + 1) * fp
    vt, pt, on, op = _timing(volume, 60, planes, fp, onsets=[5.03, 35.71, 65.2])
    vt2 = np.arange(60) * volume
    bounding = [(0, int(np.searchsorted(vt2, 5.03)), 19), (20, int(np.searchsorted(vt2, 35.71)), 39),
                (40, int(np.searchsorted(vt2, 65.2)), 59)]
    on = [vt2[b[1]] - 0.2 for b in bounding]
    rois = pd.DataFrame(dict(roi=['DL5', 'VA2', 'DM1'], z=[0, 4, 7], row_centroid=[10.0, 50.0, 90.0],
                             n_rows=[128, 128, 128]))
    s = M.sample_rows('2023-05-10/1', 'orn', 'megamat1', _trials(bounding, ['2h', 'IaA', 'pa']), on, op, pt, fp, rois)
    assert len(s) == 9
    assert (s.n_in_pulse >= 2).all()
    assert ((s.t_early >= 0) & (s.t_early < volume)).all()
    assert np.allclose(s.t_late - s.t_early, volume)
    assert (s.late_margin_s > 0).all()
    # the planes' samples sit a frame period apart within a volume (plane 0's first sample in the pulse may be the
    # next volume's, where its own in the onset's volume came before the onset)
    t = s[s.trial == 0].set_index('roi').t_early
    assert (t['VA2'] - t['DL5']) % volume == pytest.approx(4 * fp)
    assert t['DM1'] - t['VA2'] == pytest.approx(3 * fp)


def test_sample_rows_one_and_two_thirds_seconds_misses_some_trials():
    # 9 planes and a flyback: a volume of 1.66 s holds two samples in a 3 s pulse only when the first comes early
    fp, planes = 0.16622, 9
    volume = (planes + 1) * fp
    vt = np.arange(200) * volume
    pt = M.plane_sample_times(vt, fp, planes, 1)
    phases = np.linspace(0.0, volume * 0.999, 20)
    bounding, on = [], []
    for i, ph in enumerate(phases):
        s0 = 10 * i
        on.append(vt[s0 + 4] + ph - volume / 2)
        bounding.append((s0, s0 + 4, s0 + 9))
    rois = pd.DataFrame(dict(roi=['DL5'], z=[4], row_centroid=[np.nan], n_rows=[128]))
    s = M.sample_rows('f/1', 'pn_dendrite', 'megamat1', _trials(bounding, ['2h'] * 20), on, [2.995] * 20, pt, fp, rois)
    two = s.n_in_pulse >= 2
    assert two.any() and not two.all()
    # two samples exactly where the first falls before 2.995 - one volume
    assert (two == (s.t_early < 2.995 - volume)).all()
    assert (s.loc[~two, 'late_volume'] == -1).all() and s.loc[~two, 't_late'].isna().all()


def _samples(units, odors, n_rep, fail=()):
    rows = []
    t = 0
    for o in odors:
        for r in range(n_rep):
            for u in units:
                n = 1 if (u, o, r) in fail else 2
                rows.append(dict(stage='orn', fly='f', recording='megamat1', roi=u, plane=0, trial=t, odor=o,
                                 n_in_pulse=n))
            t += 1
    return pd.DataFrame(rows)


def test_fly_readable_strict_and_per_pair():
    units, odors = ['A', 'B'], ['2h', 'IaA']
    ok = M.fly_readable(_samples(units, odors, 3), units, odors, {'megamat1': True})
    assert ok['readable'] and ok['readable_per_pair'] and ok['entries'] == 12 and ok['share'] == 1
    assert ok['min_trials_ok'] == 3
    # one trial short: strict fails, per pair still reads (two other trials)
    one = M.fly_readable(_samples(units, odors, 3, fail={('A', '2h', 1)}), units, odors, {'megamat1': True})
    assert not one['readable'] and one['readable_per_pair'] and one['failing'] == ['A']
    assert one['entries_ok'] == 11 and one['min_trials_ok'] == 2
    # every trial of a pair short: both fail
    allf = {('B', 'IaA', r) for r in range(3)}
    bad = M.fly_readable(_samples(units, odors, 3, fail=allf), units, odors, {'megamat1': True})
    assert not bad['readable'] and not bad['readable_per_pair'] and bad['pairs_ok'] == 3
    # times not known: nothing passes; a glomerulus not in the traces: missing
    nk = M.fly_readable(_samples(units, odors, 3), units, odors, {'megamat1': False})
    assert not nk['readable'] and nk['entries_ok'] == 0
    miss = M.fly_readable(_samples(units, odors, 3), units + ['C'], odors, {'megamat1': True})
    assert not miss['readable'] and not miss['readable_per_pair'] and miss['missing'] == ['C (megamat1)']
    # an odor the recordings lack
    lack = M.fly_readable(_samples(units, odors, 3), units, odors + ['pa'], {'megamat1': True})
    assert not lack['readable'] and lack['odors_not_found'] == ['pa']


def test_readable_needs_six_orn_and_five_dendrite_flies():
    def rows(n_orn, n_pn, pp=None):
        r = [dict(stage='orn', fly=f'o{i}', readable=i < n_orn, readable_per_pair=True) for i in range(9)]
        r += [dict(stage='pn_dendrite', fly=f'p{i}', readable=i < n_pn,
                   readable_per_pair=(i < pp) if pp is not None else True) for i in range(7)]
        return pd.DataFrame(r)
    assert M.readable(rows(6, 5))['readable']
    v = M.readable(rows(6, 4, pp=4))
    assert not v['readable'] and v['by_stage'] == {'orn': True, 'pn_dendrite': False}
    assert not v['readable_per_pair'] and v['readable_flies_per_pair'] == {'orn': 9, 'pn_dendrite': 4}
    assert M.readable(rows(9, 0))['readable_per_pair']
    assert not M.readable(rows(5, 7))['readable']


def test_valve_pulses_and_edges():
    t = np.arange(0, 20, 0.001)
    v = np.where(((t >= 2) & (t < 5)) | ((t >= 12) & (t < 15)), 5.0, 0.0)
    p = M.valve_pulses(t, v, 0.0, 10.0)
    assert len(p) == 1
    assert p.onset_s.iloc[0] == pytest.approx(2.0) and p.open_s.iloc[0] == pytest.approx(3.0)
    assert len(M.valve_pulses(t, v, 0.0, 20.0)) == 2


def test_recording_known_checks():
    acq = dict(frame_period_s=0.16622, frames_per_volume=9, n_frames=9 * 4)
    tm = dict(frame_period_s=0.16622, frame_period_max_dev_s=3e-5, bounding_frames=[[0, 1, 3]],
              valve=dict(onset_s=[1.0]), volume_times=[0, 1, 2, 3])
    assert M.recording_known(acq, tm, [[0, 1, 3]], 1)['known']
    assert not M.recording_known(acq, dict(tm, frame_period_max_dev_s=0.01), [[0, 1, 3]], 1)['known']
    assert not M.recording_known(acq, tm, [[0, 2, 3]], 1)['bounding_equal']
    assert not M.recording_known(acq, dict(tm, frame_period_s=0.25), [[0, 1, 3]], 1)['frame_period']


# ---------------------------------------------------------------------------
# part I: the lab's window and the identity

def _trace(n_rois=3, seed=0):
    rng = np.random.default_rng(seed)
    F = 100 + rng.normal(0, 1, size=(30, n_rois))
    bounding = [(0, 5, 14), (15, 20, 29)]
    F[5:7] += 40
    F[20:22] += np.array([10, -60, 30])[:n_rois]
    return F, bounding


def test_lab_window_mean_and_maxabs():
    F, bounding = _trace()
    W = M.lab_window(F, bounding, stat='mean')
    base = F[0:5].mean(axis=0)
    assert np.allclose(W[0], ((F[5:7] - base) / base).mean(axis=0))
    from al_analysis.al_util import sign_preserving_maxabs
    Wm = M.lab_window(F, bounding, stat='maxabs')
    base2 = F[15:20].mean(axis=0)
    post = pd.DataFrame((F[20:22] - base2) / base2)
    assert np.allclose(Wm[1], np.asarray(sign_preserving_maxabs(post), dtype=float))
    assert Wm[1, 1] < 0
    assert M.repeats_of(['2h', 'IaA', '2h', None, '2h']) == [0, 0, 1, 0, 2]


def test_identity_compare_exact_and_not():
    a = pd.DataFrame(dict(fly='f', unit=['A', 'B', 'A'], odor=['2h', '2h', 'IaA'], repeat=0, value=[0.1, 0.2, 0.3]))
    assert M.identity_compare(a, a)['exact']
    b = a.copy()
    b.loc[1, 'value'] += 1e-3
    r = M.identity_compare(a, b)
    assert not r['exact'] and r['n_over_tol'] == 1 and r['max_abs_diff'] == pytest.approx(1e-3)
    c = pd.concat([a, a.iloc[:1].assign(unit='C')], ignore_index=True)
    r = M.identity_compare(a, c)
    assert not r['exact'] and r['n_missing'] == 1 and r['missing'] == ['f C 2h 0']
    # ours may hold more than theirs (glomeruli the loader dropped)
    assert M.identity_compare(c, a)['exact']


def test_traces_refused_before_the_lock(tmp_path, monkeypatch):
    lock = tmp_path / 'E196_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    lock.write_text(json.dumps(dict(status='draft (skeleton)')))
    for fn in (M.part_identity, M.part_windows, M.part_planted, M.part_score, M.part_plan, M.part_step2):
        with pytest.raises(M.TracesNotAllowed):
            fn(log=lambda m: None)
    with pytest.raises(M.TracesNotAllowed):
        M.part_read('t-1', log=lambda m: None)
    with pytest.raises(M.TracesNotAllowed):
        M.load_trace('2023-05-10/1', 'megamat1')
    def signed(**kw):
        d = dict(status='locked', **kw)
        return dict(d, sha256=M.lock_sha(d))
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(signed(traces_allowed=dict(allowed=False)))
    assert M.require_traces_allowed(signed(traces_allowed=dict(allowed=True)))['status'] == 'locked'
    # a lock whose contents changed after it was signed
    changed = dict(signed(traces_allowed=dict(allowed=False)), traces_allowed=dict(allowed=True))
    with pytest.raises(M.TracesNotAllowed, match='sha256'):
        M.require_traces_allowed(changed)
    # the committed lock records Tom's word (2026-12-22 about 16:53); as it was before his word, it refused the traces
    committed = json.loads((M.H.HERE / 'experiments' / 'E196_lock.json').read_text())
    assert M.require_traces_allowed(committed)['traces_allowed']['allowed'] is True
    before = {k: v for k, v in committed.items() if k != 'sha256_before_traces'}
    before['traces_allowed'] = dict(allowed=False, words=None, when=None)
    assert M.lock_sha(before) == committed['sha256_before_traces']
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(dict(before, sha256=committed['sha256_before_traces']))


# ---------------------------------------------------------------------------
# amendment a1: windows by time, the pair rule, the flies read, the identity's tiers

def _a1_brute(t, open_s, fp):
    """a1's samples found by looping over every sample (independent of `a1_samples`)."""
    early = late = None
    for k, x in enumerate(t):
        if early is None and 0.5 <= x < 1.25:
            early = k
        if late is None and x >= 2.0 and x + fp / 2 <= open_s and x < open_s:
            late = k
    return early, late


def test_a1_read_set_at_one_phase_of_a_one_and_two_thirds_second_volume():
    # the dendrite flies' scan: 9 planes and a flyback, 1.662 s volumes; every trial starts at the same phase
    fp, planes = 0.16622, 9
    volume = (planes + 1) * fp
    vt = np.arange(300) * volume
    pt = M.plane_sample_times(vt, fp, planes, 1)
    phase = 0.37
    bounding, on = [], []
    for i in range(6):
        s0 = 12 * i
        on.append(vt[s0 + 4] + phase - volume / 2)
        bounding.append((s0, s0 + 4, s0 + 10))
    rois = pd.DataFrame(dict(roi=[f'g{z}' for z in range(planes)], z=range(planes), row_centroid=np.nan, n_rows=128))
    s = M.sample_rows('f/1', 'pn_dendrite', 'megamat1', _trials(bounding, ['2h'] * 3 + ['IaA'] * 3), on, [2.995] * 6,
                      pt, fp, rois)
    want = set()
    for z in range(planes):
        t = pt[bounding[0][0]:bounding[0][2] + 1, z] - on[0]
        e, l_ = _a1_brute(t, 2.995, fp)
        if e is not None and l_ is not None:
            want.add(f'g{z}')
    got = set(s[s.a1_read].roi)
    assert got == want and 0 < len(want) < planes
    # at one phase each plane is read on every trial or on none, so a pair is read on all three repeats or on none
    per = s.groupby(['roi', 'odor']).a1_read.sum()
    assert set(per) <= {0, 3}
    # the read samples lie in a1's windows, the late one's whole frame before the valve's fall
    r = s[s.a1_read]
    assert ((r.a1_t_early >= 0.5) & (r.a1_t_early < 1.25)).all()
    assert ((r.a1_t_late >= 2.0) & (r.a1_t_late + fp / 2 <= 2.995)).all()
    assert (r.a1_t_late - r.a1_t_early).round(6).isin([round(volume, 6)]).all()


def test_a1_samples_edges_and_none_after_the_fall():
    fp, op = 0.16622, 2.995
    # 0.01 s after the valve's fall is never late, nor is a frame that ends after it
    assert M.a1_samples(np.array([0.8, op + 0.01]), op, fp) == (0, -1)
    assert M.a1_samples(np.array([0.8, op - fp / 2 + 0.001]), op, fp) == (0, -1)
    assert M.a1_samples(np.array([0.8, op - fp / 2]), op, fp) == (0, 1)
    # early is 0.5 <= t < 1.25, late from 2.0
    assert M.a1_samples(np.array([0.4999, 2.0]), op, fp) == (-1, 1)
    assert M.a1_samples(np.array([0.5, 1.9999]), op, fp) == (0, -1)
    assert M.a1_samples(np.array([1.25, 2.4]), op, fp) == (-1, 1)
    # over random volumes and phases: never a late sample at or after the fall, and as the brute force finds
    rng = np.random.default_rng(0)
    for _ in range(500):
        vol = rng.uniform(1.3, 1.7)
        t = rng.uniform(-vol, 0) + np.arange(6) * vol
        o = rng.uniform(2.5, 3.1)
        e, l_ = M.a1_samples(t, o, fp)
        be, bl = _a1_brute(t, o, fp)
        assert (e, l_) == (-1 if be is None else be, -1 if bl is None else bl)
        if l_ >= 0:
            assert t[l_] < o


def _a1_samples_table(read):
    """Sample rows of one fly, recording 'r', ROIs x odors x 3 repeats; `read[(roi, odor)]` the repeats read."""
    rows, t = [], 0
    for o in ('2h', 'IaA'):
        for rep in range(3):
            for u in ('DL5', 'VM2', 'DA1'):
                rows.append(dict(stage='orn', fly='f', recording='r', roi=u, plane=1, trial=t, odor=o,
                                 a1_read=rep < read.get((u, o), 0), n_in_pulse=2))
            t += 1
    return pd.DataFrame(rows)


def test_pair_rule_at_one_two_and_three_repeats():
    smp = _a1_samples_table({('DL5', '2h'): 1, ('VM2', '2h'): 2, ('DA1', '2h'): 3, ('DL5', 'IaA'): 2})
    pr = M.pair_reads(smp, ['DL5', 'VM2', 'DA1'], ['2h', 'IaA'], dict(r=True)).set_index(['unit', 'odor'])
    assert pr.loc[('DL5', '2h'), 'repeats_read'] == 1 and not pr.loc[('DL5', '2h'), 'read']
    assert pr.loc[('VM2', '2h'), 'read'] and pr.loc[('DA1', '2h'), 'read'] and pr.loc[('DL5', 'IaA'), 'read']
    assert not pr.loc[('VM2', 'IaA'), 'read'] and pr.loc[('VM2', 'IaA'), 'repeats_read'] == 0
    # a recording whose times are not known reads nothing
    assert not M.pair_reads(smp, ['DA1'], ['2h'], dict(r=False)).read.any()
    # the fly: 3 of 6 pairs read; read only with 100 or more pairs and its times known
    fa = M.fly_a1(smp, ['DL5', 'VM2', 'DA1'], ['2h', 'IaA'], dict(r=True))
    assert (fa['a1_pairs'], fa['a1_pairs_read'], fa['a1_glomeruli_read']) == (6, 3, 3)
    assert fa['a1_trials_both'] == 1 + 2 + 3 + 2 and not fa['a1_readable']
    assert M.A1_MIN_PAIRS == 100 and M.A1_MIN_REPEATS == 2


def test_pair_masks_leave_unread_repeats_and_pairs_out_of_both_windows():
    long = pd.DataFrame(dict(fly='f', unit=['a'] * 3 + ['b'] * 3, odor='o', repeat=[0, 1, 2] * 2,
                             a1_read=[True, True, False, True, False, False],
                             entry_two=[True, False, False, True, True, True],
                             early=1.0, late=2.0, early_dff=0.1, late_dff=0.2, t_early=0.8, t_late=2.4,
                             entry_early=3.0, entry_late=4.0, entry_t_early=0.3, entry_t_late=1.9))
    x = M.pair_masks(long)
    a, b = x[x.unit == 'a'], x[x.unit == 'b']
    # pair a: two repeats read, the third NaN in both windows; pair b: one repeat read, so not read at all
    assert list(a.early.isna()) == [False, False, True] and list(a.late.isna()) == [False, False, True]
    assert a.pair_read.all() and not b.pair_read.any() and b[['early', 'late', 't_early', 't_late']].isna().all().all()
    # the entry's windows beside, on pairs with two inside on two or more repeats
    assert not a.entry_pair.any() and a.entry_early.isna().all()
    assert b.entry_pair.all() and b.entry_early.notna().all()


def test_readable_a1_and_coverage():
    rows = []
    for s, n, ok in (('orn', 9, 6), ('pn_dendrite', 7, 5)):
        for i in range(n):
            rows.append(dict(stage=s, fly=f'{s}{i}', a1_readable=i < ok, a1_pairs_read=150 if i < ok else 50,
                             a1_pairs=500))
    fl = pd.DataFrame(rows)
    v = M.readable_a1(fl)
    assert v['readable'] and v['readable_flies'] == dict(orn=6, pn_dendrite=5)
    assert v['pairs']['orn'] == dict(read=6 * 150 + 3 * 50, of=9 * 500)
    fl.loc[fl.fly == 'pn_dendrite0', 'a1_readable'] = False
    assert not M.readable_a1(fl)['readable']
    pairs = pd.DataFrame(dict(stage='pn_dendrite', fly=['a', 'a', 'b', 'b'], unit=['DL5', 'VM2', 'DL5', 'VM2'],
                              odor=['2h', '2h', '2h', 'IaA'], plane=[1, 3, 2, 3], read=[True, False, True, False]))
    c = M.a1_coverage(pairs).set_index(['level', 'key'])
    assert c.loc[('glomerulus', 'DL5'), 'pairs_read'] == 2 and c.loc[('glomerulus', 'DL5'), 'flies_reading'] == 2
    assert c.loc[('glomerulus', 'VM2'), 'share_read'] == 0 and c.loc[('glomerulus', 'VM2'), 'flies_reading'] == 0
    assert c.loc[('plane', '3'), 'pairs'] == 2 and c.loc[('odor', '2h'), 'pairs_read'] == 2


def test_identity_tiers_exact_near_and_not_read():
    rng = np.random.default_rng(0)
    rows = []
    for fly in ('exact', 'near', 'slope', 'noisy', 'missing'):
        for u in range(10):
            for o in range(17):
                rows.append(dict(fly=fly, unit=f'g{u}', odor=f'o{o}', repeat=0, value=rng.lognormal(-1, 1)))
    theirs = pd.DataFrame(rows)
    ours = theirs.copy()
    f = ours.fly
    ours.loc[f == 'exact', 'value'] += 1e-8
    ours.loc[f == 'near', 'value'] *= 1.03
    ours.loc[f == 'slope', 'value'] *= 1.10
    ours.loc[f == 'noisy', 'value'] += rng.normal(0, 0.5, (f == 'noisy').sum())
    ours = ours[~((ours.fly == 'missing') & (ours.unit == 'g0') & (ours.odor == 'o0'))]
    t = M.identity_tiers(ours, theirs).set_index('fly')
    assert t.loc['exact', 'tier'] == 'exact'
    assert t.loc['near', 'tier'] == 'near' and t.loc['near', 'slope'] == pytest.approx(1.03)
    assert t.loc['slope', 'tier'] == 'not read' and t.loc['slope', 'r'] == pytest.approx(1.0)
    assert t.loc['noisy', 'tier'] == 'not read' and t.loc['noisy', 'r'] < M.NEAR_R
    assert t.loc['missing', 'tier'] == 'not read' and t.loc['missing', 'n_found'] == 169
    # (z) by the identity only where too few flies remain on the population tables
    tiers = {'orn_population': pd.DataFrame(dict(fly=[f'o{i}' for i in range(9)], tier=['exact'] * 5 + ['near'] +
                                                 ['not read'] * 3)),
             'pn_dendrite_population': pd.DataFrame(dict(fly=[f'd{i}' for i in range(7)], tier=['exact'] * 7))}
    read = dict(orn=[f'o{i}' for i in range(9)], pn_dendrite=[f'd{i}' for i in range(7)])
    z = M.identity_z(tiers, read)
    assert not z['z'] and len(z['flies_left']['orn']) == 6
    tiers['orn_population'].loc[0, 'tier'] = 'not read'
    assert M.identity_z(tiers, read)['z']
    # a fly the identity leaves but a1 does not read is not counted
    assert M.identity_z(tiers, dict(orn=['o1'], pn_dendrite=read['pn_dendrite']))['flies_left']['orn'] == ['o1']


# ---------------------------------------------------------------------------
# step 1: the samples, their noise unit and the readers

def test_sample_windows_and_noise_sd():
    F, bounding = _trace(seed=1)
    ev = np.array([[5, 6, 5], [20, 20, 21]])
    lv = np.array([[14, 7, -1], [29, 21, 22]])
    sw = M.sample_windows(F, bounding, ev, lv)
    base = F[0:5].mean(axis=0)
    assert sw['early'][0, 1] == pytest.approx((F[6, 1] - base[1]) / base[1])
    assert sw['late'][0, 0] == pytest.approx((F[14, 0] - base[0]) / base[0])
    assert np.isnan(sw['late'][0, 2])
    # noise: pooled over the two trials' pre-odor volumes, 4 + 4 degrees of freedom
    assert np.allclose(sw['pre_dof'], 8)
    pre = [(F[s:o] - F[s:o].mean(axis=0)) / F[s:o].mean(axis=0) for s, o, _ in bounding]
    sd = np.sqrt(sum(((p - p.mean(axis=0)) ** 2).sum(axis=0) for p in pre) / 8)
    assert np.allclose(M.noise_sd(sw['pre_ss'], sw['pre_dof']), sd)
    assert np.isnan(M.noise_sd(np.array([1.0]), np.array([0.0]))[0])


def test_fly_arrays_place_the_long_rows():
    long = pd.DataFrame(dict(unit=['A', 'B', 'A'], odor=['2h', '2h', 'IaA'], repeat=[0, 2, 1], early=[1.0, 2.0, 3.0],
                             late=[0.5, 1.0, 1.5]))
    a = M.fly_arrays(long, ['A', 'B'], ['2h', 'IaA'])
    assert a['early'].shape == (3, 2, 2)
    assert a['early'][0, 0, 0] == 1.0 and a['early'][2, 1, 0] == 2.0 and a['late'][1, 0, 1] == 1.5
    assert np.isnan(a['early'][1, 1, 1])


def _flies(n_flies=8, n_units=30, n_odors=17, form='scaling', size=0.7, noise=0.3, seed=0, t_late=None):
    """Planted flies in noise units, the late truth planted at full weight (the samples at the pulse's end)."""
    from experiments import E179_fall_form as E179
    rng = np.random.default_rng(seed)
    wins, truths = {}, {}
    for i in range(n_flies):
        x = rng.lognormal(0.3, 1.0, size=(n_units, n_odors))
        lt = E179.plant(x, form, size)
        wins[f'f{i}'] = dict(early=x[None] + noise * rng.standard_normal((3, n_units, n_odors)),
                             late=lt[None] + noise * rng.standard_normal((3, n_units, n_odors)))
        truths[f'f{i}'] = x
    return wins, truths


def test_stage_windows_on_a_planted_recording(tmp_path, monkeypatch):
    # one fly, one recording of 1.662 s volumes, 2 odors x 3 repeats at one phase, 9 ROIs (one per plane); the trace is
    # planted: 100 before the odor, 100 + 10 x (the ROI's index + 1) x (1 + volume index in the trial) after it
    import types
    fp, planes = 0.16622, 9
    volume = (planes + 1) * fp
    n_vol = 80
    vt = np.arange(n_vol) * volume
    pt = M.plane_sample_times(vt, fp, planes, 1)
    rois = [f'g{z}' for z in range(planes)]
    bounding, on, odors = [], [], ['2h'] * 3 + ['IaA'] * 3
    for i in range(6):
        s0 = 12 * i
        on.append(vt[s0 + 4] + 0.37 - volume / 2)
        bounding.append((s0, s0 + 4, s0 + 10))
    F = np.full((n_vol, planes), 100.0)
    for s0, o, e in bounding:
        for k, v in enumerate(range(o, e + 1)):
            F[v] = 100.0 + 10.0 * (np.arange(planes) + 1) * (1 + k)
    F += np.random.default_rng(0).normal(0, 0.5, F.shape)
    trials = _trials(bounding, odors)
    rz = pd.DataFrame(dict(roi=rois, z=range(planes), row_centroid=np.nan, n_rows=128))
    inv = M.sample_rows('f/1', 'orn', 'r', trials, on, [2.995] * 6, pt, fp, rz)
    d = dict(allowed=True)
    lock = dict(status='locked', traces_allowed=d)
    lock['sha256'] = M.lock_sha(lock)
    monkeypatch.setattr(M, 'read_flies', lambda stage: ['f/1'])
    monkeypatch.setattr(M, 'recordings', lambda fly: ['r'])
    monkeypatch.setattr(M, 'analysis_dir', lambda fly, rec: tmp_path)
    monkeypatch.setattr(M, 'raw_dir', lambda fly, rec=None: tmp_path)
    monkeypatch.setattr(M, 'load_trace', lambda fly, rec, lk: pd.DataFrame(F, columns=rois))
    monkeypatch.setattr(M, 'cached_trials', lambda ad: trials)
    monkeypatch.setattr(M, 'cached_bounding', lambda ad: bounding)
    monkeypatch.setattr(M, 'recording_timing', lambda fly, rec: dict(
        volume_times=list(vt), frame_period_s=fp, valve=dict(onset_s=on, open_s=[2.995] * 6)))
    monkeypatch.setattr(M, 'acquisition', lambda path: dict(planes=planes, flyback=1))
    monkeypatch.setattr(M, 'recording_rois', lambda ad: rz[['roi', 'z']])
    monkeypatch.setattr(M, 'loader_units', lambda stage: {'f/1': rois})
    monkeypatch.setattr(M, '_D', lambda: types.SimpleNamespace(MEGAMAT_ODORS=['2h', 'IaA']))
    sw = M.stage_windows('orn', lock, inv)
    long, course = sw['long'], sw['course']
    read = set(inv[inv.a1_read].roi)
    assert 0 < len(read) < planes
    # a1's samples on the read ROIs, NaN on the others in both windows
    assert set(long[long.pair_read].unit) == read and long[~long.pair_read][['early', 'late']].isna().all().all()
    # the early and late samples are the planted volumes: dF/F = 0.1 x (index + 1) x (1 + volumes after the first odor)
    x = long[long.pair_read].merge(inv[['trial', 'roi', 'a1_early_volume', 'a1_late_volume']],
                                   left_on=['trial', 'unit'], right_on=['trial', 'roi'])
    first = x.trial.map(dict(enumerate(b[1] for b in bounding)))
    idx = x.unit.str[1:].astype(int) + 1
    assert np.allclose(x.early_dff, 0.1 * idx * (1 + x.a1_early_volume - first), atol=0.02)
    assert np.allclose(x.late_dff, 0.1 * idx * (1 + x.a1_late_volume - first), atol=0.02)
    assert (x.a1_late_volume - x.a1_early_volume == 1).all()
    # the windows per fly: repeats x units x odors
    assert sw['wins']['f/1']['early'].shape == (3, planes, 2)
    # the course holds every sample of every glomerulus by its time; responders as multiples of the lab's window
    assert len(course) == sum(e - s0 + 1 for s0, _, e in bounding) * planes
    assert course.responder.all() and np.isfinite(course.value_rel).all()
    c0 = course[(course.unit == 'g0') & (course.t > 0)]
    assert c0.t_after_end.max() > 0 and (course.t < 0).any()


def test_step1_parts_end_to_end_on_planted_recordings(tmp_path, monkeypatch):
    # six ORN and five dendrite flies (one recording each, 17 odors x 3 repeats at random phases of a 1.662 s volume),
    # every response planted to keep 0.7 of its level from the third volume on: windows, planted check and score run
    import types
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
    trials = _trials(bounding, odors)
    rz = pd.DataFrame(dict(roi=rois, z=range(planes), row_centroid=np.nan, n_rows=128))
    flies = {s: [f'{s[:3]}{i}/1' for i in range(M.MIN_READABLE_FLIES[s])] for s in M.STAGES}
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
    monkeypatch.setattr(M, 'loader_units', lambda stage: {f: rois for f in flies[stage]})
    monkeypatch.setattr(M, '_D', lambda: types.SimpleNamespace(MEGAMAT_ODORS=odors_all))
    w = M.part_windows(log=lambda m: None)
    for st in M.STAGES:
        assert w[st]['rise_guard']['ok'] and w[st]['pairs_read'] > 0 and 'entry_windows' in w[st]
        assert 'strength' not in json.dumps(w[st])
    wt = pd.read_csv(tmp_path / 'data' / M.WINDOWS_DATA / 'window_tables.csv')
    assert wt[~wt.pair_read][['early', 'late']].isna().all().all()
    assert set(pd.read_csv(res / 'windows_course.csv').set) == {'all', 'responders'}
    M.part_planted(log=lambda m: None)
    M._write_json(res / 'identity.json', dict(z=False))
    M._write_json(res / 'inventory.json', dict(verdict_a1=dict(readable=True)))
    sc = M.part_score(log=lambda m: None)
    assert sc['under'] == 'amendment a1' and sc['outcome']['text'].startswith('Under amendment a1')
    assert all(c['written'].startswith('under amendment a1') for c in sc['classes'].values())
    # the identity leaves too few flies: (z) under a1
    M._write_json(res / 'identity.json', dict(z=True))
    assert M.part_score(log=lambda m: None)['outcome']['letter'] == 'z'


def test_kept_and_odor_pooled(monkeypatch, tmp_path):
    wins, _ = _flies(n_flies=4, form='subtraction', size=1.5)
    flies = sorted(wins)
    k = M.kept(wins, flies)
    assert 0 < k['late_over_early'] < 1
    draws = np.random.default_rng(0).integers(0, 4, size=(50, 4))
    kd = M.kept(wins, flies, draws)
    assert kd['lo'] <= kd['late_over_early'] <= kd['hi']
    assert not hasattr(M, 'strength_by_odor')   # not read under a1
    # each odor's late over early on the flies pooled: only the read pairs count
    monkeypatch.setattr(M.H, 'shared_dir', lambda: tmp_path)
    long = pd.DataFrame(dict(fly=['a', 'a', 'b', 'b', 'b', 'b'], unit=['x', 'x', 'x', 'x', 'y', 'y'],
                             odor=['o', 'o', 'o', 'o', 'o', 'o'], early=[3.0, 3.0, 3.0, 3.0, 3.0, 3.0],
                             late=[3.0, 3.0, 1.0, 1.0, 9.0, 9.0], pair_read=[True, True, True, True, False, False]))
    o = M.odor_pooled(long, ['o', 'p']).set_index('odor')
    assert o.loc['o', 'fly_pairs'] == 2 and o.loc['o', 'flies'] == 2
    assert o.loc['o', 'rate_early'] == 1.0 and o.loc['o', 'late_over_early'] == pytest.approx(0.5)
    assert o.loc['p', 'fly_pairs'] == 0 and np.isnan(o.loc['p', 'late_over_early'])


def test_stage_class_edges():
    h = lambda a, b: {'fit': a, 'held': b}
    assert M.stage_class(h(0.7, 0.8), h(1.3, 1.2), True)['cls'] == 'made'
    assert M.stage_class(h(0.7, 0.8), h(1.3, 1.2), False)['cls'] == 'other_form'
    assert M.stage_class(h(0.7, 0.84), h(0.8, 0.9), False)['cls'] == 'other_form'
    assert M.stage_class(h(0.95, 0.90), h(1.3, 0.8), False)['cls'] == 'not_before'
    assert M.stage_class(h(0.7, 0.87), h(1.3, 1.2), True)['cls'] == 'near_tie'
    assert M.stage_class(h(0.7, 0.8), h(1.3, 0.9), True)['cls'] == 'near_tie'
    assert M.stage_class(h(0.7, np.nan), h(1.3, 1.2), True)['cls'] == 'not_read'
    # under amendment a1: every class says so; "another form" carries its case
    for c in (M.stage_class(h(0.7, 0.8), h(1.3, 1.2), True), M.stage_class(h(0.95, 0.9), h(1.3, 0.8), False)):
        assert c['written'].startswith('under amendment a1: ')
    o = M.stage_class(h(0.7, 0.8), h(1.3, 1.2), False)
    assert o['case'] == 'index over 1, not named' and M.OTHER_FORM_NOT_NAMED in o['written']
    u = M.stage_class(h(0.7, 0.8), h(0.8, 0.9), False, named_under_1=True)
    assert u['cls'] == 'other_form' and u['case'] == 'index under 1' and M.OTHER_FORM_NOT_NAMED not in u['written']
    assert M.OTHER_FORM_NOT_NAMED in M.stage_class(h(0.7, 0.8), h(0.8, 0.9), False, named_under_1=False)['written']
    # the rise guard: where it fails, "not before the calyx" is not given (a near-tie)
    g = M.stage_class(h(0.95, 0.90), h(1.3, 0.8), False, rise_ok=False)
    assert g['cls'] == 'near_tie' and g['case'] == 'the rise guard fails'
    assert M.stage_class(h(0.7, 0.8), h(1.3, 1.2), True, rise_ok=False)['cls'] == 'made'


def test_rise_guard_on_the_pooled_course():
    rng = np.random.default_rng(0)
    t = rng.uniform(0.5, 1.25, 4000)
    fly = np.repeat(['a', 'b'], 2000)
    risen = pd.DataFrame(dict(fly=fly, t=t, value=np.ones_like(t) + rng.normal(0, 0.01, t.size)))
    r = M.rise_guard(risen)
    assert r['ok'] and r['ratio'] == pytest.approx(1.0, abs=0.01) and r['flies'] == 2
    # still rising: 0.5 to 0.75 s at half of 0.75 to 1.25 s
    rising = risen.assign(value=np.where(t < 0.75, 0.5, 1.0))
    r = M.rise_guard(rising)
    assert not r['ok'] and r['ratio'] == pytest.approx(0.5)
    # the edge: 0.9 of the second part passes
    edge = risen.assign(value=np.where(t < 0.75, 0.9, 1.0))
    assert M.rise_guard(edge)['ok']
    assert M.rise_guard(risen[risen.t >= 0.75])['status'] == 'not read'


def test_outcome_and_follows():
    c = lambda d, o='not_before': {'pn_dendrite': dict(cls=d), 'orn': dict(cls=o)}
    assert M.outcome(True, False, c('made'))['letter'] == 'z'
    assert M.outcome(False, True, c('made'))['letter'] == 'z'
    oc = M.outcome(True, True, c('made'))
    assert oc['letter'] == 'a' and oc['beside'] == []
    assert M.outcome(True, True, c('made', 'made'))['beside'] == ['b']
    assert M.outcome(True, True, c('not_before'))['letter'] == 'c'
    assert M.outcome(True, True, c('other_form'))['letter'] == 'd'
    nt = M.outcome(True, True, c('near_tie'))
    assert nt['letter'] is None and 'near_tie' in nt['text']
    # every text under amendment a1, with the entry's (z) beside
    for oc in (M.outcome(True, False, c('made')), M.outcome(True, True, c('made')), nt):
        assert oc['text'].startswith('Under amendment a1: ') and oc['under'] == 'amendment a1'
        assert "entry's own stop rule" in oc['entry_rule'] and '(z)' in oc['entry_rule']
    d = M.outcome(True, True, {'pn_dendrite': dict(cls='other_form', case='index over 1, not named'),
                               'orn': dict(cls='not_before')})
    assert d['letter'] == 'd' and M.OTHER_FORM_NOT_NAMED in d['text']
    assert M.outcome(True, True, c('made'), dict(cls='part'))['beside'] == ['e']
    assert M.follows('a', [], True, False) == dict(step2=True, imposed=True)
    assert M.follows('c', ['b'], False, True) == dict(step2=True, imposed=False)
    assert M.follows('c', [], False, False) == dict(step2=False, imposed=False)


def test_course_decay_and_carry():
    rng = np.random.default_rng(0)
    t = rng.uniform(-1, 4, 4000)
    v = np.where(t >= 0, 3.0, 0.0) + rng.normal(0, 0.1, t.size)
    course = pd.DataFrame(dict(stage='orn', fly=np.repeat(['a', 'b'], 2000), unit='x', odor='o', t=t, t_after_end=t - 3,
                               value_noise=v, value_rel=v / 3.0, responder=t > -0.5))
    smp = M.course_sets(course)
    assert set(smp.set) == {'all', 'responders'}
    c = M.pooled_course(smp)
    r = c[(c.set == 'responders') & (c.n_samples > 0)]
    # the responders as multiples of their own lab-window response
    assert r[r.bin_lo >= 0]['mean'].mean() == pytest.approx(1.0, abs=0.02)
    a = c[(c.set == 'all') & (c.n_samples > 0)]
    assert a[a.bin_lo >= 0]['mean'].mean() == pytest.approx(3.0, abs=0.05)
    assert a[a.bin_hi <= 0]['mean'].abs().max() < 0.05
    assert set(c.set) == {'all', 'responders'}
    td = rng.uniform(0, 3, 3000)
    tau = M.decay_tau(td, 4.0 * np.exp(-td / 0.8))
    assert tau == pytest.approx(0.8, rel=0.1)
    assert np.isnan(M.decay_tau(td, np.ones_like(td)))
    assert M.carry_share(np.array([2.0]), np.array([1.0]), np.array([0.5]), np.array([2.0]), 1.5) == pytest.approx(
        2 * np.exp(-1.0))


# ---------------------------------------------------------------------------
# step 1: planted forms through the samples' own times

def _weights(truths, rng, volume=1.5, open_s=3.0):
    we, wl = {}, {}
    for f, x in truths.items():
        te = rng.uniform(0, volume, size=(3,) + x.shape)
        we[f] = M.plant_weight(te, open_s)
        wl[f] = M.plant_weight(te + volume, open_s)
    return we, wl


def test_plant_weight_and_timed_values():
    w = M.plant_weight(np.array([-0.5, 0.0, 1.5, 3.0, 4.0]), 3.0)
    assert np.allclose(w, [0, 0, 0.5, 1, 1])
    x = np.array([4.0])
    assert M.planted_values(x, 'scaling', 0.5, np.array([0.5]))[0] == pytest.approx(3.0)
    assert M.planted_values(x, 'subtraction', 2.0, np.array([1.0]))[0] == pytest.approx(2.0)


@pytest.mark.parametrize('form', M.PLANT_FORMS)
def test_solve_size_timed_reaches_the_target(form):
    _, truths = _flies(n_flies=3, n_units=20)
    rng = np.random.default_rng(1)
    we, wl = _weights(truths, rng)
    flies = sorted(truths)
    size = M.solve_size_timed([truths[f] for f in flies], [we[f] for f in flies], [wl[f] for f in flies], form, 0.678)
    assert np.isfinite(size)
    fall = M.planted_fall_timed([truths[f] for f in flies], [we[f] for f in flies], [wl[f] for f in flies], form, size)
    assert fall == pytest.approx(0.678, abs=1e-4)
    # out of reach: no fall at all with weights of 0
    z = [np.zeros_like(we[f]) for f in flies]
    assert np.isnan(M.solve_size_timed([truths[f] for f in flies], z, z, form, 0.678))


def test_planted_check_names_scaling_and_subtraction():
    wins, truths = _flies(n_flies=8, n_units=30, noise=0.3)
    rng = np.random.default_rng(2)
    we, wl = _weights(truths, rng)
    draws = np.random.default_rng(0).integers(0, 8, size=(40, 8))
    tab, s = M.planted_check('orn', wins, we, wl, n_draws=3, draws=draws)
    assert set(tab.form) == set(M.PLANT_FORMS) and len(tab) == 9
    by = tab.groupby('form')['index'].mean()
    # the subtraction takes the weakest most (index over 1), the compression the strongest (under 1)
    assert by['subtraction'] > 1 > by['compression']
    assert abs(np.log(by['scaling'])) < abs(np.log(by['subtraction']))
    assert (tab[tab.form == 'subtraction'].cls == 'subtraction').all()
    assert np.allclose(tab.kept[tab.form == 'scaling'].mean(), tab.kept.mean(), atol=0.3)
    # named needs 18 of 20 draws: 3 draws never name a form
    assert not any(v['named'] for v in s['named'].values())
    assert s['sizes']['scaling'] < 1


# ---------------------------------------------------------------------------
# step 2: reads, input scaling, combined runs and classes

def test_planned_rows_and_budget():
    r = M.planned_rows()
    assert len(r) == 12 and sum(x['kind'] == 'identity' for x in r) == 4
    assert [x['order'] for x in r] == list(range(12))
    ri = M.planned_rows(imposed=True)
    assert len(ri) == 18 <= M.READ_CAP
    assert ri[-1]['tag'] == 'A1_imposed_late_megamat_M1' and ri[0]['tag'] == 'A1_record_megamat_real'
    assert len({x['tag'] for x in ri}) == 18


def test_lab_path_scales_averages_and_keeps_the_record():
    # the record's own means: two flies, every panel; fly a's largest absolute value 2, fly b's 4 (on another panel)
    record = pd.DataFrame(dict(fly=['a', 'a', 'b', 'b', 'b'], panel=['megamat', 'megamat', 'megamat', 'megamat', 'v2'],
                               odor=['2h', '2h', '2h', 'IaA', 'x'], odor1=['2h @ -3', '2h @ -3', '2h @ -3', 'IaA @ -3',
                                                                          'x @ -2'],
                               unit=['D', 'DA2', 'D', 'D', 'D'], value=[1.0, -2.0, 0.5, 1.5, -4.0]))
    sc = M.record_scales(record, avg_flymax=3.0)
    assert sc['a'] == pytest.approx(1.5) and sc['b'] == pytest.approx(0.75)
    cols = pd.MultiIndex.from_tuples([('megamat', '2h @ -3'), ('megamat', 'IaA @ -3')], names=['panel', 'odor'])
    coef = 2.0
    # the record's input, as the lab's path makes it: coef x scale x mean, averaged over the flies with the pair
    rec_in = pd.DataFrame([[coef * (1.5 * 1.0 + 0.75 * 0.5) / 2, coef * 0.75 * 1.5],
                           [coef * 1.5 * -2.0, -7.0]], index=pd.Index(['D', 'DA2'], name='glomerulus'), columns=cols)
    own = record[record.panel == 'megamat'][['fly', 'unit', 'odor', 'value']]
    got, m = M.lab_path(own, sc.to_dict(), coef, rec_in)
    assert np.allclose(got.loc['D'].to_numpy(), rec_in.loc['D'].to_numpy())
    assert got.loc['DA2', ('megamat', '2h @ -3')] == pytest.approx(rec_in.loc['DA2', ('megamat', '2h @ -3')])
    # a pair no fly reads keeps the record's value
    assert got.loc['DA2', ('megamat', 'IaA @ -3')] == -7.0
    # a window at half the record in every pair of fly a and b: the fall passes into the input (the record's scale)
    win = own.assign(value=own.value * 0.5)
    w, _ = M.lab_path(win, sc.to_dict(), coef, rec_in)
    assert w.loc['D', ('megamat', '2h @ -3')] == pytest.approx(0.5 * rec_in.loc['D', ('megamat', '2h @ -3')])
    # a fly without a scale is left out; a pair read by one fly is that fly's
    one = pd.DataFrame(dict(fly=['a', 'z'], unit=['D', 'D'], odor=['2h', '2h'], value=[1.0, 100.0]))
    o, m = M.lab_path(one, sc.to_dict(), coef, rec_in)
    assert o.loc['D', ('megamat', '2h @ -3')] == pytest.approx(coef * 1.5) and int(m.flies.iloc[0]) == 1


def test_window_fly_means_and_dendrite_table():
    wt = pd.DataFrame(dict(stage='pn_dendrite', fly=['a', 'b', 'a', 'b'], unit=['DL5', 'DL5', 'VM2', 'VM2'],
                           odor='2h', early=[4.0, 2.0, np.nan, np.nan], late=[2.0, 1.0, np.nan, np.nan],
                           early_dff=[0.4, 0.2, np.nan, np.nan], late_dff=[0.2, 0.1, np.nan, np.nan],
                           lab=[5.0, 3.0, 6.0, 2.0], pair_read=[True, True, False, False]))
    fm = M.window_fly_means(wt, 'pn_dendrite', 'early')
    assert list(fm.value) == [0.4, 0.2]
    assert list(M.window_fly_means(wt, 'pn_dendrite', 'late', flies=['b'], unit='noise').value) == [1.0]
    t = M.dendrite_table(wt, 'early')
    assert t.loc['DL5', '2h'] == pytest.approx(3.0)
    # no fly reads VM2 with 2h: the record's value (the flies' mean of the lab's window), in the same unit
    assert t.loc['VM2', '2h'] == pytest.approx(4.0)


@dataclasses.dataclass
class _Run:
    tag: str
    conditions: dict
    info: dict = None


def test_combined_run_takes_the_inputs_windows():
    def run(tag, v):
        return _Run(tag, {c: dict(bouton_win=v, claw_win=v + 1, pn_win=v + 2) for c in ('on', 'off')}, {})
    c = M.combined_run(run('r', 0), run('e', 10), run('l', 20))
    assert c.conditions['on']['bouton_win'] == 0
    assert c.conditions['on']['bouton_early_win'] == 10 and c.conditions['off']['claw_late_win'] == 21
    assert c.info['e196_inputs'] == ['r', 'e', 'l']


def test_step2_class_and_letter():
    inside = dict(pn_bouton=dict(kept=0.68, index=1.2), kc_claw=dict(kept=0.5, index=1.3))
    part = dict(pn_bouton=dict(kept=0.85, index=0.9), kc_claw=dict(kept=0.8, index=0.9))
    none = dict(pn_bouton=dict(kept=0.98, index=1.0), kc_claw=dict(kept=0.97, index=1.0))
    assert M.step2_class(dict(real=inside, M1=inside))['cls'] == 'makes'
    assert M.step2_class(dict(real=inside, M1=part))['cls'] == 'part'
    assert M.step2_class(dict(real=inside, M1=none))['cls'] == 'near_tie'
    assert M.step2_class(dict(real=none, M1=none))['cls'] == 'none'
    lo = dict(pn_bouton=dict(kept=0.68, index=0.9), kc_claw=dict(kept=0.5, index=1.3))
    assert M.step2_class(dict(real=lo, M1=lo))['cls'] == 'part'
    lt = M.step2_letter(dict(F=dict(cls='none'), A1=dict(cls='part')))
    assert lt['e'] and lt['cls'] == 'part' and lt['named'] == ['A1']
    assert not M.step2_letter(dict(F=dict(cls='near_tie'), A1=dict(cls='none')))['e']
    # the imposed arm is a lead: it gives no (e) alone
    li = M.step2_letter({'F': dict(cls='none'), 'A1': dict(cls='none'), M.IMPOSED_KEY: dict(cls='makes')})
    assert not li['e'] and li['cls'] == 'none' and set(li['bases']) == {'F', 'A1'}


def test_patched_input_reaches_megamat_only():
    from experiments import E134_population_baseline as B
    seen = []
    orig = B.build_family
    try:
        B.build_family = lambda label, panel, params=None, orn=None, extra_kws=None: seen.append((panel, orn))
        win = pd.DataFrame([[1.0]])
        with M._PatchedInput(win):
            B.build_family('A1', 'megamat', {})
            B.build_family('A1', 'validation2', {})
            B.build_family('A1', 'megamat', {}, orn='given')
        B.build_family('A1', 'megamat', {})
        assert seen[0][1] is win and seen[1][1] is None and seen[2][1] == 'given' and seen[3][1] is None
        with M._PatchedInput(None):
            B.build_family('A1', 'megamat', {})
        assert seen[4][1] is None
    finally:
        B.build_family = orig


def test_run_read_sends_the_imposed_arm_to_run_imposed(monkeypatch):
    seen = []
    monkeypatch.setattr(M, 'run_imposed', lambda row, lock=None: seen.append((row['tag'], lock)) or 'ran')
    row = dict(tag='A1_imposed_early_megamat_real', base='A1', window='early', wiring='real', imposed=True,
               kind='read')
    assert M.run_read(row, None, lock={'x': 1}) == 'ran' and seen == [(row['tag'], {'x': 1})]
    with pytest.raises(ValueError, match='ORN input of record'):
        M.run_read(row, pd.DataFrame([[1.0]]))


def _e135_lock(monkeypatch, glomeruli=('DL5', 'VM2'), odors=('2h', 'IaA')):
    """E135's lock and odors made small (no shared data read)."""
    from experiments import E135_antennal_lobe_dendrites as E135
    monkeypatch.setattr(E135, 'read_lock', lambda path=None: dict(glomeruli=list(glomeruli)))
    monkeypatch.setattr(E135, 'MEGAMAT_ODORS', tuple(odors))
    return E135


def _window_tables(drop=()):
    """Window tables of two dendrite flies on DL5, VM2 and VA4 (not one of E135's glomeruli) with 2h and IaA: a is read
    on every pair, b on DL5 alone; VM2 with IaA is read by no fly (the record's lab window there)."""
    rows = []
    for f, read in (('a', {'DL5', 'VM2'}), ('b', {'DL5'})):
        for u in ('DL5', 'VM2', 'VA4'):
            for o in ('2h', 'IaA'):
                if (u, o) in drop:
                    continue
                ok = u in read and not (u == 'VM2' and o == 'IaA')
                e = {'DL5': 4.0, 'VM2': 6.0, 'VA4': 1.0}[u] + (0.5 if o == 'IaA' else 0.0) + (1.0 if f == 'b' else 0.0)
                rows.append(dict(stage='pn_dendrite', fly=f, unit=u, odor=o, early=e if ok else np.nan,
                                 late=e / 2 if ok else np.nan, early_dff=np.nan, late_dff=np.nan, lab=10.0 + e,
                                 pair_read=ok))
    return pd.DataFrame(rows)


def test_imposed_dendrites_record_and_windows(monkeypatch):
    E135 = _e135_lock(monkeypatch)
    rec = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=['DL5', 'VM2'], columns=['2h', 'IaA'])
    monkeypatch.setattr(E135, 'dendrite_means', lambda units, gl: rec if (units, list(gl)) == (E135.FIT_UNITS,
                                                                                                ['DL5', 'VM2']) else None)
    # the record: E135's own dendrite means, E142's table
    assert M.imposed_dendrites('record') is rec
    wt = _window_tables()
    t = M.imposed_dendrites('early', wt=wt)
    assert list(t.index) == ['DL5', 'VM2'] and list(t.columns) == ['2h', 'IaA']
    # the read pairs' flies' mean; VM2 with IaA, read by no fly, keeps the record's lab window (the flies' mean)
    assert t.loc['DL5', '2h'] == pytest.approx((4.0 + 5.0) / 2) and t.loc['VM2', '2h'] == pytest.approx(6.0)
    assert t.loc['VM2', 'IaA'] == pytest.approx((16.5 + 17.5) / 2)
    assert M.imposed_dendrites('late', wt=wt).loc['DL5', 'IaA'] == pytest.approx((4.5 + 5.5) / 4)
    with pytest.raises(RuntimeError, match='lacks 1'):
        M.imposed_dendrites('early', wt=_window_tables(drop={('VM2', '2h')}))
    with pytest.raises(ValueError):
        M.imposed_dendrites('middle', wt=wt)


def test_imposed_kws_is_a1s_normalization_with_the_table(monkeypatch):
    from experiments import E136_stage_population_fit as F
    monkeypatch.setattr(F, 'a1_kws', lambda wiring, panel, orn, z: F.pn_norm_kws(z))
    z = dict(aplpn=-1.86, kckc=1.17, inhadd=3.48, inhsc=0.0895)
    pt = dict(z=z, pn_kws=F.pn_norm_kws(z))
    old = F.MEASURE
    assert M.imposed_kws('real', pt, dict(pn_rates='table')) == dict(F.pn_norm_kws(z), pn_rates='table')
    assert F.MEASURE == old
    with pytest.raises(RuntimeError, match='normalization'):
        M.imposed_kws('real', dict(z=z, pn_kws=dict(pn_inhadd=1.0, pn_inhsc=2.0)), dict(pn_rates='table'))
    with pytest.raises(RuntimeError):
        M.imposed_kws('real', pt, {})


def test_table_differ():
    a = pd.DataFrame([[1.0, np.nan], [3.0, 4.0]], index=['x', 'y'], columns=['2h', 'IaA'])
    assert M.table_differ(a, a.loc[['y', 'x'], ['IaA', '2h']]) == 0
    assert M.table_differ(a, a.assign(IaA=[np.nan, 5.0])) == 1
    assert M.table_differ(a, a.rename(index={'y': 'z'})) == -1
    # a difference in the last digits, as between hosts (E142's M1 run on viki): counted exactly, not within the tolerance
    b = a.assign(**{'2h': a['2h'] + 1.4e-14})
    assert M.table_differ(a, b) == 2 and M.table_differ(a, b, tol=M.IMPOSED_TABLE_TOL_HZ) == 0
    assert M.table_differ(a, a.assign(IaA=[1.0, 4.0]), tol=1e-9) == 1
    assert M.table_max_abs_diff(a, b) == pytest.approx(1.4e-14, rel=0.2) and M.table_max_abs_diff(a, a) == 0.0
    assert M.table_max_abs_diff(a, a.assign(IaA=[1.0, 4.0])) == np.inf
    assert np.isnan(M.table_max_abs_diff(a, a.rename(index={'y': 'z'})))


class _Stage:
    """A PN stage on three glomeruli (DA2 outside E135's) and two odors, as E135's `arm_table` reads it."""
    glomeruli = ['DL5', 'VM2', 'DA2']
    odors = ['2h', 'IaA']

    def run(self, reading='stage'):
        return pd.DataFrame([[10.0, 20.0], [30.0, 40.0], [5.0, 6.0]], index=self.glomeruli, columns=self.odors)

    def rate_bounds(self):
        r = self.run()
        return r * 0 - 1e3, r * 0 + 1e3


def test_run_imposed_at_e142s_saved_parameters(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from experiments import E136_stage_population_fit as F
    from experiments import E142_imposed_calyx_runs as E142
    E135 = _e135_lock(monkeypatch)
    rec_den = pd.DataFrame([[4.0, 3.0], [2.0, 1.0]], index=['DL5', 'VM2'], columns=['2h', 'IaA'])
    monkeypatch.setattr(E135, 'dendrite_means', lambda units, gl: rec_den)
    wt = _window_tables()
    monkeypatch.setattr(M, 'window_dendrite_table', lambda window, lock=None: M.dendrite_table(wt, window))
    monkeypatch.setattr(M, 'require_traces_allowed', lambda lock=None: dict(lock or {}))
    z = dict(aplpn=-1.86, kckc=1.17, inhadd=3.48, inhsc=0.0895)
    pt = dict(z=z, pn_kws=F.pn_norm_kws(z))
    monkeypatch.setattr(F, 'a1_kws', lambda wiring, panel, orn, zz: F.pn_norm_kws(zz))
    monkeypatch.setattr(E142, 'a1_point', lambda: dict(pt))
    for name in ('hold_a1', 'hold'):
        monkeypatch.setattr(E142, name, lambda *a, **k: pytest.fail('no new hold'))
    monkeypatch.setattr(F, 'hold_at', lambda *a, **k: pytest.fail('no new hold'))
    seen = {}

    class _Ctx:
        def __init__(self, lane, a1=None, identity=True, a1pt=None, **kw):
            self.glomeruli = ['DL5', 'VM2']
            seen['ctx'] = dict(identity=identity, a1pt=a1pt)

        def stage(self, panel, wiring, pn_stage):
            seen['stage'] = (panel, wiring, pn_stage)
            return _Stage(), dict(pn_inhadd=1.0, pn_inhsc=2.0, port=dict(ok=True))

    monkeypatch.setattr(E142, 'Step1', _Ctx)
    orn = pd.DataFrame([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], index=_Stage.glomeruli, columns=['2h @ -3', 'IaA @ -3'])
    monkeypatch.setattr(E135, 'panel_orn', lambda panel: orn)
    counts = pd.DataFrame([[0.0, 2.0], [3.0, 0.0]], columns=['2h', 'IaA'])
    out = {c: dict(spike_counts=counts.copy(), responses=(counts > 1).astype(float)) for c in ('on', 'off')}
    run_out = {'out': out}

    def build(panel, wiring, params, orn_, kws):
        seen['build'] = dict(panel=panel, wiring=wiring, params=dict(params), orn=orn_, kws=dict(kws))
        return SimpleNamespace(orn=orn)

    def run(panel, wiring, built, params, params_off):
        seen['run'] = dict(params=dict(params), params_off=dict(params_off))
        return {c: {k: v.copy() for k, v in d.items()} for c, d in run_out['out'].items()}

    monkeypatch.setattr(E135, '_build', build)
    monkeypatch.setattr(E135, '_run', run)
    monkeypatch.setattr(E135, 'run_pn_check', lambda *a, **k: dict(ok=True))
    monkeypatch.setattr(E135, 'e134_pn_rates', lambda cond: None)
    monkeypatch.setattr(E135, 'imposed_run_check', lambda *a, **k: dict(named=False))
    # E142's saved run and its table: the record's dendrites ranked onto the stage's own rates
    saved_table, _, _ = E135.arm_table(E135.Arm('megamat', 'imposed'), _Stage(), rec_den, ['DL5', 'VM2'])
    p = dict(fixed_thr=41.9, wAPLKC_scale=0.83)
    p_off = dict(fixed_thr=41.9, wAPLKC_scale=0.0)
    saved = SimpleNamespace(tag='megamat_a1stage_imposed_real', conditions=out,
                            info=dict(a1_point=pt, a1=dict(aplpn=0.155, kckc=3.24), params=p, params_off=p_off,
                                      table_sha256='t'))
    monkeypatch.setattr(M, 'e142_saved', lambda wiring: saved)
    tables = {'megamat_a1stage_imposed_real': saved_table}
    monkeypatch.setattr(M, 'e142_saved_table', lambda tag: tables[tag])
    rows = {r['window']: r for r in M.planned_rows(imposed=True) if r['imposed'] and r['wiring'] == 'real'}
    # the identity: the record's table rebuilds E142's and the run at E142's saved parameters returns its run
    rr = M.run_imposed(rows['record'], lock=dict(sha256='s'))
    assert rr['differ_from_start'] == dict(on=0, off=0) and rr['imposed']['table_differ_from_e142'] == 0
    assert seen['build']['params'] == p and seen['run'] == dict(params=p, params_off=p_off)
    assert seen['build']['orn'] is None and seen['stage'] == ('megamat', 'real', 'A1')
    assert seen['ctx']['identity'] is False and seen['ctx']['a1pt'] == pt
    kws = seen['build']['kws']
    assert {k: kws[k] for k in pt['pn_kws']} == pt['pn_kws']
    # route 1's pn_rates in the input's own columns, the stage's glomeruli outside E135's left to the model (NaN)
    pr = kws['pn_rates']
    assert list(pr.columns) == list(orn.columns) and pr.loc['DA2'].isna().all()
    assert pr.loc[['DL5', 'VM2']].to_numpy().tolist() == saved_table.loc[['DL5', 'VM2']].to_numpy().tolist()
    assert rr['imposed']['dendrites'].startswith("E135's dendrite_means") and rr['start_run'] is saved
    # a window: its own arrangement, ranked onto the same rates; it need not return E142's run
    run_out['out'] = {c: dict(spike_counts=counts * 0, responses=counts * 0) for c in ('on', 'off')}
    re = M.run_imposed(rows['early'], lock=dict(sha256='s'))
    assert re['differ_from_start']['on'] > 0 and re['imposed']['dendrites'] == "window_dendrite_table('early')"
    tab = re['table'].loc[['DL5', 'VM2']].to_numpy()
    assert sorted(tab.ravel()) == [10.0, 20.0, 30.0, 40.0]
    # the early window puts VM2 with IaA (no fly reads it: the record's lab window, 17) above every read pair, the
    # record the reverse: every entry of the table moves
    assert re['table'].loc['VM2', 'IaA'] == 40.0 and re['table'].loc['DL5', '2h'] == 10.0
    assert saved_table.loc['VM2', 'IaA'] == 10.0 and re['imposed']['table_differ_from_e142'] == 4
    # the identity row fails where the run differs, or where the record's table does not rebuild E142's
    with pytest.raises(RuntimeError, match='differs from megamat_a1stage_imposed_real'):
        M.run_imposed(rows['record'], lock=dict(sha256='s'))
    # a table that differs from E142's in the last digits only rebuilds it (the tolerance), and the run is still exact
    run_out['out'] = out
    tables['megamat_a1stage_imposed_real'] = saved_table + 1e-12
    ri = M.run_imposed(rows['record'], lock=dict(sha256='s'))
    assert ri['imposed']['table_differ_from_e142'] == 0
    assert 0 < ri['imposed']['table_max_abs_diff_from_e142'] < M.IMPOSED_TABLE_TOL_HZ
    run_out['out'] = {c: dict(spike_counts=counts * 0, responses=counts * 0) for c in ('on', 'off')}
    seen.pop('build')
    tables['megamat_a1stage_imposed_real'] = saved_table.assign(IaA=saved_table.IaA + 1)
    with pytest.raises(RuntimeError, match='does not rebuild'):
        M.run_imposed(rows['record'], lock=dict(sha256='s'))
    assert 'build' not in seen
    # A1's classed point moved since E142's run
    monkeypatch.setattr(E142, 'a1_point', lambda: dict(pt, z=dict(z, kckc=1.0)))
    with pytest.raises(RuntimeError, match='no longer'):
        M.run_imposed(rows['early'], lock=dict(sha256='s'))
    with pytest.raises(ValueError):
        M.run_imposed(dict(rows['early'], base='F'), lock=dict(sha256='s'))


def test_e142_arm_is_its_main_arm_on_a1s_stage():
    a = M.e142_arm()
    assert (a.panel, a.name, a.table, a.pn_stage) == ('megamat', 'a1stage_imposed', 'imposed', 'A1')
    from experiments import E142_imposed_calyx_runs as E142
    assert E142.tag_of(a, 'M1') == 'megamat_a1stage_imposed_M1'


def test_part_read_keeps_the_record_input_for_imposed_rows(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setattr(M, 'require_traces_allowed', lambda lock=None: dict(sha256='s'))
    rl = [r for r in M.planned_rows(imposed=True) if r['imposed'] and r['wiring'] == 'real']
    pd.DataFrame(rl).to_csv(tmp_path / 'read_list.csv', index=False)
    monkeypatch.setattr(M, 'window_input', lambda *a, **k: pytest.fail('a window ORN input for an imposed row'))
    seen = []
    monkeypatch.setattr(M, 'run_read', lambda row, orn, lock=None: seen.append((row['tag'], orn, lock)) or {})

    def save(row, rr, lane, orn):
        p = tmp_path / f'reads_test_{lane}.csv'
        old = pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag'])
        pd.concat([old, pd.DataFrame([dict(tag=row['tag'])])]).to_csv(p, index=False)
        return dict(seconds=1.0, rate_on=0.1, rate_off=0.2)

    monkeypatch.setattr(M, 'save_read', save)
    assert M.part_read('t-1', max_rss_gb=None, log=lambda m: None) == 3
    assert [s[0] for s in seen] == ['A1_imposed_record_megamat_real', 'A1_imposed_early_megamat_real',
                                    'A1_imposed_late_megamat_real']
    assert all(s[1] is None and s[2] == dict(sha256='s') for s in seen)


def test_part_step2_reads_the_imposed_arm_as_a_lead(tmp_path, monkeypatch):
    from kcq import stage_readings as R
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setattr(M, 'require_traces_allowed', lambda lock=None: dict(sha256='s'))
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    monkeypatch.setattr(R, 'FlyCache', lambda: None)
    loaded = []

    def load(tag, dirs=None):
        loaded.append(tag)
        return _Run(tag, {c: dict(bouton_win=0, claw_win=0) for c in ('on', 'off')}, {})

    monkeypatch.setattr(R, 'load_step3_run', load)
    # planted readings: the bases keep their responders (no (e)); the imposed arm's lie inside the flies' intervals
    planted = {'A1': dict(pn_bouton=0.98, kc_claw=0.97), 'F': dict(pn_bouton=0.97, kc_claw=0.98),
               M.IMPOSED_KEY: dict(pn_bouton=0.68, kc_claw=0.5)}

    class _E179:
        WIRINGS = ('real', 'P1', 'P2', 'M1')
        EARLY, LATE = 'early', 'late'

        @staticmethod
        def model_windows(run, st, wi, flies):
            k = planted[run.info['e196_inputs'][0].rsplit('_record_megamat_', 1)[0]][st]
            return dict(ratio=k, rate=dict(early=0.1, late=0.1 * k), regions_same=True)

        @staticmethod
        def model_index(mw):
            return dict(index=1.3, status='read')

    monkeypatch.setattr(M, '_E179', lambda: _E179)
    pd.DataFrame(M.planned_rows(imposed=True)).to_csv(tmp_path / 'read_list.csv', index=False)
    assert M.imposed_listed()
    rec = M.part_step2(log=lambda m: None)
    assert set(rec['classes']) == set(M.BASES) and not rec['e']['e']
    assert rec['imposed']['cls'] == 'makes' and rec['imposed']['lead'] and not rec['imposed']['gives_e']
    assert {f'A1_imposed_{w}_megamat_M1' for w in M.INPUTS} <= set(loaded)
    s2 = pd.read_csv(tmp_path / 'step2.csv')
    assert len(s2) == 12 and set(s2[s2.imposed].base) == {M.IMPOSED_KEY}
    assert json.loads((tmp_path / 'step2.json').read_text())['imposed']['cls'] == 'makes'
    # no imposed arm listed: none read
    pd.DataFrame(M.planned_rows()).to_csv(tmp_path / 'read_list.csv', index=False)
    loaded.clear()
    rec = M.part_step2(log=lambda m: None)
    assert rec['imposed'] is None and not any('imposed' in t for t in loaded)
    assert len(pd.read_csv(tmp_path / 'step2.csv')) == 8


# ---------------------------------------------------------------------------
# the lock's draft

def test_lock_draft_and_part_lock(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    lock = tmp_path / 'E196_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    monkeypatch.setattr(M, 'loader_flies', lambda s: [f'{s}{i}' for i in range(M.N_LOADER_FLIES[s])])
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    inv = dict(files={}, verdict=dict(readable=False), summary={}, time='t', host='h')
    d = M.lock_draft(inv)
    assert d['status'] == 'draft' and d['traces_allowed']['allowed'] is False
    ids = [p['id'] for p in d['open_points_step0'] + d['open_points']]
    assert len(ids) == len(set(ids))
    assert d['flies']['orn']['halves']['fit'] and len(d['step2']['reads']) == 18
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(d)
    M._write_json(M.results_dir() / 'inventory.json', inv)
    lock.write_text('{}')
    M.part_lock(log=lambda m: None)
    assert json.loads(lock.read_text())['status'] == 'draft'
    assert (M.results_dir() / 'lock_draft.json').read_text() == lock.read_text()
    lock.write_text(json.dumps(dict(status='locked')))
    with pytest.raises(PermissionError):
        M.part_lock(log=lambda m: None)


def test_final_lock_under_a1_and_toms_word(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    lock = tmp_path / 'E196_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', lock)
    monkeypatch.setattr(M, 'loader_flies', lambda s: [f'{s}{i}' for i in range(M.N_LOADER_FLIES[s])])
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    rows = [dict(stage=s, fly=f'{s}{i}', a1_readable=True) for s in M.STAGES for i in range(M.N_LOADER_FLIES[s])]
    M.results_dir().mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(M.results_dir() / 'inventory_flies.csv', index=False)
    inv = dict(files={}, verdict=dict(readable=False, readable_flies=dict(orn=8, pn_dendrite=0)), summary={},
               time='t', host='h')
    M._write_json(M.results_dir() / 'inventory.json', inv)
    lock.write_text(json.dumps(dict(status='draft')))
    with pytest.raises(RuntimeError, match='a1 verdict'):
        M.part_lock(log=lambda m: None, final=True)
    inv['verdict_a1'] = dict(readable=True, readable_flies=dict(orn=9, pn_dendrite=7))
    M._write_json(M.results_dir() / 'inventory.json', inv)
    rec = M.part_lock(log=lambda m: None, final=True)
    assert rec['status'] == 'locked' and rec['traces_allowed']['allowed'] is False
    assert rec['amendment_a1']['time'] == '2026-12-21 11:59' and 'claude-fable-5-2' in rec['amendment_a1']['planner']
    assert 'no response value read' in rec['amendment_a1']['written']
    # both rules with both verdicts
    assert rec['rules']['entry']['outcome'] == 'z' and rec['rules']['entry']['verdict']['readable'] is False
    assert rec['rules']['a1']['outcome'] is None and rec['rules']['a1']['verdict']['readable'] is True
    # the rulings in place of the open points: every drafted point ruled
    assert 'open_points' not in rec and 'open_points_step0' not in rec
    ruled = {r['id'] for r in rec['rulings']}
    assert {p['id'] for p in (*M.OPEN_POINTS, *M.OPEN_POINTS_LOCK)} <= ruled and 'measures' in ruled
    assert rec['a1']['early_s'] == [0.5, 1.25] and rec['a1']['late_from_s'] == 2.0
    assert rec['sha256'] == M.lock_sha(rec)
    assert (M.results_dir() / M.LOCK_NAME).read_bytes() == lock.read_bytes()
    # the final lock still refuses the traces; it is not rewritten
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(rec)
    with pytest.raises(PermissionError):
        M.part_lock(log=lambda m: None, final=True)
    with pytest.raises(ValueError):
        M.allow_traces('', 'now', log=lambda m: None)
    # Tom's word, recorded: the gate opens on the lock as given (the committed-file checks are not run here)
    a = M.allow_traces('yes, read them', '2026-12-21 13:00', recorded_by='hal test', log=lambda m: None)
    assert a['sha256_before_traces'] == rec['sha256'] and a['sha256'] == M.lock_sha(a) != rec['sha256']
    assert M.require_traces_allowed(json.loads(lock.read_text()))['traces_allowed']['words'] == 'yes, read them'
    assert (M.results_dir() / M.LOCK_NAME).read_bytes() == lock.read_bytes()
    # the default path checks that the lock is committed: this temporary one is not
    with pytest.raises(M.TracesNotAllowed, match='not committed'):
        M.require_traces_allowed()


def test_read_flies_takes_the_readable_ones(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    pd.DataFrame(dict(stage=['orn', 'orn', 'pn_dendrite', 'pn_dendrite'], fly=['b', 'a', 'c', 'd'],
                      readable=[True, True, False, True], readable_per_pair=[True, True, True, True],
                      a1_readable=[True, True, True, False])).to_csv(tmp_path / 'inventory_flies.csv', index=False)
    # amendment a1's flies by default
    assert M.READABLE_COLUMN == 'a1_readable'
    assert M.read_flies('orn') == ['a', 'b']
    assert M.read_flies('pn_dendrite') == ['c']
    assert M.read_flies('pn_dendrite', 'readable') == ['d']
    # once part I has run: only the flies the identity leaves (exact or near on their population table)
    ident = dict(flies_left=dict(orn=['b'], pn_dendrite=['c']))
    assert M.read_flies('orn', identity=ident) == ['b']
    M._write_json(tmp_path / 'identity.json', ident)
    assert M.read_flies('orn') == ['b'] and M.read_flies('pn_dendrite') == ['c']


# ---------------------------------------------------------------------------
# the write-up's tables and the archive's parameters (saved results and runs only)

def _odor_rows():
    # two stages, three odors: the dendrites' rates fall by half on average, unevenly over the odors
    return pd.DataFrame(dict(
        stage=['orn'] * 3 + ['pn_dendrite'] * 3, odor=['2h', 'IaA', 'pa'] * 2,
        rate_early=[0.5, 0.4, 0.3, 0.6, 0.4, 0.2], rate_late=[0.5, 0.4, 0.3, 0.45, 0.2, 0.05],
        late_over_early=[1.0, 1.0, 1.0, 0.75, 0.5, 0.25],
        pn_bouton_late_over_early=[1.2, 1.0, 0.8, 1.2, 1.0, 0.8],
        kc_claw_late_over_early=[0.9, 1.0, 1.1, 0.9, 1.0, 1.1]))


def test_odor_relative_puts_the_ratios_in_the_entries_terms():
    rel = M.odor_relative(_odor_rows())
    d = rel[rel.stage == 'pn_dendrite'].set_index('odor')
    # the stage's ratio of the odors' mean rates, late over early: 0.7 / 1.2
    assert d.stage_ratio_of_means.iloc[0] == pytest.approx(0.7 / 1.2)
    # each odor's rate as a multiple of the odors' mean, late over the same early
    m_e, m_l = 1.2 / 3, 0.7 / 3
    assert d.loc['2h', 'relative'] == pytest.approx((0.45 / m_l) / (0.6 / m_e))
    assert d.loc['pa', 'relative'] == pytest.approx((0.05 / m_l) / (0.2 / m_e))
    # a stage that keeps every responder reads 1 everywhere
    assert np.allclose(rel[rel.stage == 'orn'].relative, 1.0)
    ag = M.odor_agreement(rel)
    assert ag['pn_dendrite']['pn_bouton']['n_odors'] == 3
    assert ag['pn_dendrite']['pn_bouton']['pearson_r'] == pytest.approx(1.0)
    assert ag['pn_dendrite']['kc_claw']['pearson_r'] == pytest.approx(-1.0)
    # 2h above 1 at both, IaA at 1 at the boutons (neither side), pa below 1 at both
    assert ag['pn_dendrite']['pn_bouton']['same_side'] == 2


def test_step2_shares_reads_the_way_to_the_flies():
    s2 = pd.DataFrame(dict(base=['A1', 'A1'], imposed=[False, False], wiring=['real', 'real'],
                           stage=['pn_bouton', 'kc_claw'], kept=[0.95, 0.5], index=[1.2, 0.9]))
    sh = M.step2_shares(s2).set_index('stage')
    fb, fc = M.DOWNSTREAM['pn_bouton'], M.DOWNSTREAM['kc_claw']
    assert sh.loc['pn_bouton', 'share'] == pytest.approx(0.05 / (1 - fb['late_over_early']))
    assert not sh.loc['pn_bouton', 'inside'] and not sh.loc['pn_bouton', 'third']
    assert sh.loc['pn_bouton', 'index_over_1'] and not sh.loc['kc_claw', 'index_over_1']
    assert sh.loc['kc_claw', 'inside'] and sh.loc['kc_claw', 'third']
    assert sh.loc['kc_claw', 'flies_lo'] == fc['lo'] and sh.loc['kc_claw', 'flies_hi'] == fc['hi']


def _saved_read(rd, tag, base, window, wiring, imposed=False, inhadd=1017.3, scale=1.0):
    """A saved read as save_read leaves it: <tag>_run.json, both conditions' spike counts and the ORN input."""
    p = dict(fixed_thr=40.0 * scale, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.37, wPNAPL_scale=1e-3,
             wKCKC_scale=26.4)
    info = dict(model=base, reading='read', experiment=M.EXPERIMENT, tag=tag, wiring=wiring, panel='megamat',
                window=window, imposed=imposed, params=p, params_off=dict(p, wAPLKC_scale=0.0, wAPLPN_scale=0.0),
                start_run=f'{base}_start_{wiring}', host='h', lane='h-1', time='t', hold='none')
    if imposed:
        info['imposed_arm'] = dict(pn_inhadd=inhadd, pn_inhsc=598.85, dendrites=f"window_dendrite_table('{window}')",
                                   table_sha256='abc', table_differ_from_e142=470, clip_n_clipped=1)
    (rd / f'{tag}_run.json').write_text(json.dumps(info))
    for c, n in (('on', 7), ('acute_off', 11)):
        pd.DataFrame(np.arange(6).reshape(3, 2) % n * (n // 7), columns=['2h', 'IaA']).to_parquet(
            rd / f'{tag}_{c}_spike_counts.parquet')
    pd.DataFrame(np.full((2, 2), scale), index=['DL5', 'VA2'], columns=['2h', 'IaA']).to_parquet(
        rd / f'{tag}_orn.parquet')


def _reads_and_list(tags):
    rl = pd.DataFrame([dict(tag=t, base=b, window=w, wiring=g, panel='megamat', imposed=i,
                            kind='identity' if w == 'record' else 'read', order=k)
                       for k, (t, b, w, g, i) in enumerate(tags)])
    reads = rl[['tag']].assign(differ_on=[0, 5, 7][:len(rl)], differ_off=[0, 9, 8][:len(rl)], rate_on=0.09,
                               rate_off=0.2, host='h', lane='h-1', time='t', queue_commit='q', pyolfsysm_commit='p')
    return reads, rl


def test_variant_rows_one_per_saved_read(tmp_path):
    rd = tmp_path / 'read'
    rd.mkdir()
    tags = [('A1_record_megamat_real', 'A1', 'record', 'real', False),
            ('F_early_megamat_M1', 'F', 'early', 'M1', False),
            ('A1_imposed_late_megamat_real', 'A1', 'late', 'real', True)]
    for t, b, w, g, i in tags:
        _saved_read(rd, t, b, w, g, i, scale=2.0 if w == 'early' else 1.0)
    reads, rl = _reads_and_list(tags)
    kw = dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85), F={})
    v = M.variant_rows(rd, reads, rl, kw).set_index('tag')
    assert len(v) == 3 and set(v.variant) == set(v.index)
    a = v.loc['A1_record_megamat_real']
    assert a.kind == 'identity' and a.window == 'record' and not a.imposed and a.wiring == 'real'
    assert a.fixed_thr == 40.0 and a.off_wAPLKC_scale == 0.0 and a.off_wKCKC_scale == 26.4
    assert a.pn_inhadd == 1017.3 and a.pn_inhsc == 598.85 and a.start_run == 'A1_start_real'
    assert a.max_count_on == 5 and a.max_count_off == 5 and a.queue_commit == 'q'
    f = v.loc['F_early_megamat_M1']
    assert np.isnan(f.pn_inhadd) and f.fixed_thr == 80.0 and f.differ_on == 5
    assert "early window's megamat ORN input" in f.input and f.input_sha256 != a.input_sha256
    i = v.loc['A1_imposed_late_megamat_real']
    assert i.imposed and i.table_arm == 'imposed' and i.pn_stage == 'A1' and i.table_differ_from_e142 == 470
    assert "window_dendrite_table('late')" in i.input and "imposed arm" in i.kind_words
    # an imposed record whose normalization is not its base's is refused
    _saved_read(rd, 'A1_imposed_late_megamat_real', 'A1', 'late', 'real', True, inhadd=31.4)
    with pytest.raises(ValueError, match='normalization'):
        M.variant_rows(rd, reads, rl, kw)
    # a saved run with no row in the reads or the list is refused
    _saved_read(rd, 'A1_imposed_late_megamat_real', 'A1', 'late', 'real', True)
    _saved_read(rd, 'A1_late_megamat_real', 'A1', 'late', 'real')
    with pytest.raises(ValueError, match='no row'):
        M.variant_rows(rd, reads, rl, kw)


def test_part_writeup_and_part_variants(tmp_path, monkeypatch):
    res, loc, data = tmp_path / 'res', tmp_path / 'local', tmp_path / 'data'
    for d in (res, loc / 'read', data):
        d.mkdir(parents=True)
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setitem(M.DIRS, 'local', loc)
    monkeypatch.setitem(M.DIRS, 'data', data)
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='x'))
    rd = loc / 'read'
    tags = [(M.read_tag('A1', w, 'real'), 'A1', w, 'real', False) for w in M.INPUTS]
    for t, b, w, g, i in tags:
        _saved_read(rd, t, b, w, g, i, scale={'record': 1.0, 'early': 2.0, 'late': 1.5}[w])
    for w in M.INPUTS:
        pd.DataFrame(np.full((2, 2), 10.0)).to_parquet(rd / f"{M.read_tag('A1', w, 'real', True)}_pn_table.parquet")
    reads, rl = _reads_and_list(tags)
    rl.to_csv(res / 'read_list.csv', index=False)
    reads.to_csv(res / 'reads_h_h-1.csv', index=False)
    _odor_rows().to_csv(res / 'windows_odors.csv', index=False)
    pd.DataFrame(dict(base=['A1', 'A1'], imposed=[False, False], wiring=['real', 'real'],
                      stage=['pn_bouton', 'kc_claw'], early=[0.3, 0.3], late=[0.29, 0.29], kept=[0.95, 0.97],
                      index=[1.2, 1.1])).to_csv(res / 'step2.csv', index=False)
    rec = M.part_writeup(log=lambda m: None)
    assert (res / 'writeup_odors.csv').exists() and (res / 'writeup_step2.csv').exists()
    assert rec['step2']['A1']['kept'] == [0.95, 0.97] and rec['step2']['A1']['third'] == 0
    assert rec['inputs']['orn']['early']['mean'] == 2.0 and rec['inputs']['orn']['record']['differ_from_record'] == 0
    assert rec['inputs']['orn_late_over_early_of_means'] == pytest.approx(0.75)
    assert rec['inputs']['imposed_pn_table_mean_hz'] == dict(record=10.0, early=10.0, late=10.0)
    # the archive's parameters: no simulation, the bases' kwargs by name
    monkeypatch.setattr(M, 'base_kwargs', lambda b: dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85))[b])
    M._write_json(res / 'lock.json', dict(status='locked', sha256='s', sha256_before_traces='b',
                                          traces_allowed=dict(allowed=True)))
    M._write_json(res / 'windows.json', dict(host='h', time='t', commits=dict(queue_commit='2977234abc')))
    pd.DataFrame(dict(fly=['a'], unit=['DL5'], odor=['2h'])).to_csv(data / 'window_tables.csv', index=False)
    df = M.part_variants(log=lambda m: None)
    assert len(pd.read_csv(res / 'variants.csv')) == len(df) == 3
    prov = json.loads((res / 'provenance.json').read_text())
    assert prov['bases'] == dict(A1=dict(pn_inhadd=1017.3, pn_inhsc=598.85))
    assert prov['lock']['sha256'] == 's' and prov['reads']['n'] == 3
    assert prov['window_tables']['sha256'] == M._sha256_file(data / 'window_tables.csv')
    assert prov['parts']['windows.json']['host'] == 'h' and 'writeup.json' in prov['parts']
    readme = (data / 'README.md').read_text()
    assert '1 rows' in readme and 'queue 2977234' in readme and 'No trace or movie is copied' in readme
    assert "E179's form index cannot" in readme


# ---------------------------------------------------------------------------
# step 0, beside: the PID's lags and the odor-timed re-count

def _pid_trace(rise_v=1.0, lag_on=0.15, lag_off=0.25, tau=0.05, step_v=0.0, noise=0.0005, seed=0, onset=5.0,
               open_s=3.0, fs=3000.0):
    """A synthetic PID: baseline 0.06 V, the odor arriving `lag_on` after the valve's rise and leaving `lag_off` after
    its fall with time constant `tau`, plus the valve's own step `step_v` while it is open."""
    rng = np.random.default_rng(seed)
    t = np.arange(0, onset + open_s + 8, 1 / fs)
    a, b = onset + lag_on, onset + open_s + lag_off
    up = np.where(t >= a, 1 - np.exp(-(t - a) / tau), 0.0)
    level = np.where(t >= b, up[np.searchsorted(t, b)] * np.exp(-(t - b) / tau), up)
    valve = (t >= onset) & (t < onset + open_s)
    return t, 0.06 + rise_v * level + step_v * valve + noise * rng.standard_normal(t.size), onset, onset + open_s


def test_boxcar():
    x = np.arange(10.0)
    assert np.allclose(M.boxcar(x, 1), x)
    assert M.boxcar(x, 3)[5] == pytest.approx(5.0)
    assert M.boxcar(np.ones(7), 4).tolist() == [1.0] * 7


def test_pid_pulse_lags_on_a_synthetic_trace():
    t, pid, on, off = _pid_trace()
    r = M.pid_pulse(t, pid, on, off)
    assert r['status'] == 'ok'
    assert r['baseline_v'] == pytest.approx(0.06, abs=1e-3) and r['rise_v'] == pytest.approx(1.0, abs=0.02)
    # 10 % and 50 % of an exponential rise with tau 0.05 s, after a 0.15 s lag (5 ms smoothing)
    assert r['onset_10'] == pytest.approx(0.15 + 0.05 * np.log(1 / 0.9), abs=0.01)
    assert r['onset_50'] == pytest.approx(0.15 + 0.05 * np.log(2), abs=0.01)
    assert r['offset_50'] == pytest.approx(0.25 + 0.05 * np.log(2), abs=0.01)
    assert r['offset_10'] == pytest.approx(0.25 + 0.05 * np.log(10), abs=0.01)
    assert r['onset_10'] < r['onset_50'] and r['offset_50'] < r['offset_10']


def test_pid_pulse_flat_saturated_and_edge():
    # only the valve's own ~1 mV step: flat, no lag
    t, pid, on, off = _pid_trace(rise_v=0.0, step_v=0.0012)
    r = M.pid_pulse(t, pid, on, off)
    assert r['status'] == 'flat' and np.isnan(r['onset_50'])
    # a plateau at the PID's ceiling: saturated
    t, pid, on, off = _pid_trace(rise_v=4.0)
    assert M.pid_pulse(t, pid, on, off)['status'] == 'saturated'
    # a 50 mV step at the valve's edge: not odor
    t, pid, on, off = _pid_trace(rise_v=0.0, step_v=0.05)
    assert M.pid_pulse(t, pid, on, off)['status'] == 'edge'
    # no baseline before the rise
    t, pid, on, off = _pid_trace(onset=0.05)
    assert M.pid_pulse(t, pid, on, off)['status'] == 'no_baseline'
    # the odor gone before the valve's fall: the offset lags not found, said
    t, pid, on, off = _pid_trace(lag_off=-2.0)
    r = M.pid_pulse(t, pid, on, off)
    assert np.isnan(r['offset_50']) and 'below 50 %' in r['offset_note']


def test_fly_lags_and_summary():
    p = pd.DataFrame(dict(recording=['r1', 'r1', 'r2', 'r2'], status=['ok', 'flat', 'ok', 'ok'],
                          onset_10=[0.1, np.nan, 0.12, 0.14], onset_50=[0.2, np.nan, 0.22, 0.30],
                          offset_50=[0.3, np.nan, np.nan, 0.5], offset_10=[0.6, np.nan, np.nan, 0.8],
                          rise_v=[1.0, 0.001, 0.8, 0.9], raw_max_v=[1.1, 0.07, 0.9, 1.0]))
    lag = M.fly_lags(p)
    assert lag['measured'] and lag['onset_s'] == pytest.approx(0.22) and lag['offset_s'] == pytest.approx(0.4)
    assert not M.fly_lags(p.assign(status='flat'))['measured']
    s = M.lag_summary(p.assign(fly='f'), ['fly', 'recording'])
    r1 = s[s.recording == 'r1'].iloc[0]
    assert r1.n_pulses == 2 and r1.n_ok == 1 and r1.n_flat == 1 and r1.onset_50_median == pytest.approx(0.2)
    r2 = s[s.recording == 'r2'].iloc[0]
    assert r2.offset_50_n == 1 and r2.onset_50_min == pytest.approx(0.22) and r2.onset_50_max == pytest.approx(0.3)


def test_odor_timing_recounts_the_second_sample():
    # a 1.66 s volume: valve-timed, some trials hold one sample; the odor's presence lasts 3.395 s when it arrives
    # 0.1 s after the valve opens and leaves 0.5 s after it closes, longer than two volumes (3.32 s), so every trial
    # holds two; the same lag at both ends only shifts the 2.995 s window, and some trials still hold one
    fp, planes = 0.16622, 9
    volume = (planes + 1) * fp
    vt = np.arange(200) * volume
    pt = M.plane_sample_times(vt, fp, planes, 1)
    phases = np.linspace(0.0, volume * 0.999, 20)
    bounding, on = [], []
    for i, ph in enumerate(phases):
        s0 = 10 * i
        on.append(vt[s0 + 4] + ph - volume / 2)
        bounding.append((s0, s0 + 4, s0 + 9))
    rois = pd.DataFrame(dict(roi=['DL5'], z=[4], row_centroid=[np.nan], n_rows=[128]))
    tr = _trials(bounding, ['2h'] * 20)
    valve = M.sample_rows('f/1', 'pn_dendrite', 'm', tr, on, [2.995] * 20, pt, fp, rois)
    o2, op2 = M.odor_timed(on, [2.995] * 20, 0.1, 0.5)
    assert o2[0] == pytest.approx(on[0] + 0.1) and op2[0] == pytest.approx(2.995 + 0.4)
    odor = M.sample_rows('f/1', 'pn_dendrite', 'm', tr, o2, op2, pt, fp, rois)
    assert not (valve.n_in_pulse >= 2).all() and (odor.n_in_pulse >= 2).all()
    # times are from the odor's arrival
    assert (odor.t_early >= 0).all()
    o3, op3 = M.odor_timed(on, [2.995] * 20, 0.3, 0.3)
    shifted = M.sample_rows('f/1', 'pn_dendrite', 'm', tr, o3, op3, pt, fp, rois)
    assert not (shifted.n_in_pulse >= 2).all()

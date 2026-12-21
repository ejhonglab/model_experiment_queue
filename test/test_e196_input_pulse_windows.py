"""Tests of experiments/E196_input_pulse_windows.py (E196, the megamat ORN terminals and PN dendrites over the pulse)
on synthetic timings, traces and tables: the planes' sample times, the samples inside the pulse, "readable" (strict and
per pair), the lab's window and the identity, the gate on the traces, the early and late samples and their noise unit,
planted forms through the samples' own times, the classes and the letter, step 2's reads, input scaling, combined runs
and classes, and the lock's draft. No trace, no shared data and no saved run is read."""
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
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(dict(status='locked', traces_allowed=dict(allowed=False)))
    assert M.require_traces_allowed(dict(status='locked', traces_allowed=dict(allowed=True)))['status'] == 'locked'
    # the committed lock is a draft
    with pytest.raises(M.TracesNotAllowed):
        M.require_traces_allowed(json.loads((M.H.HERE / 'experiments' / 'E196_lock.json').read_text()))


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


def test_kept_and_strength_by_odor():
    wins, _ = _flies(n_flies=4, form='subtraction', size=1.5)
    flies = sorted(wins)
    k = M.kept(wins, flies)
    assert 0 < k['late_over_early'] < 1
    draws = np.random.default_rng(0).integers(0, 4, size=(50, 4))
    kd = M.kept(wins, flies, draws)
    assert kd['lo'] <= kd['late_over_early'] <= kd['hi']
    s = M.strength_by_odor(wins, flies, [f'o{j}' for j in range(17)], 'early')
    assert s.mean() == pytest.approx(1.0, abs=0.05)


def test_stage_class_edges():
    h = lambda a, b: {'fit': a, 'held': b}
    assert M.stage_class(h(0.7, 0.8), h(1.3, 1.2), True)['cls'] == 'made'
    assert M.stage_class(h(0.7, 0.8), h(1.3, 1.2), False)['cls'] == 'other_form'
    assert M.stage_class(h(0.7, 0.84), h(0.8, 0.9), False)['cls'] == 'other_form'
    assert M.stage_class(h(0.95, 0.90), h(1.3, 0.8), False)['cls'] == 'not_before'
    assert M.stage_class(h(0.7, 0.87), h(1.3, 1.2), True)['cls'] == 'near_tie'
    assert M.stage_class(h(0.7, 0.8), h(1.3, 0.9), True)['cls'] == 'near_tie'
    assert M.stage_class(h(0.7, np.nan), h(1.3, 1.2), True)['cls'] == 'not_read'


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
    assert M.outcome(True, True, c('made'), dict(cls='part'))['beside'] == ['e']
    assert M.follows('a', [], True, False) == dict(step2=True, imposed=True)
    assert M.follows('c', ['b'], False, True) == dict(step2=True, imposed=False)
    assert M.follows('c', [], False, False) == dict(step2=False, imposed=False)


def test_course_decay_and_carry():
    rng = np.random.default_rng(0)
    t = rng.uniform(-1, 4, 4000)
    v = np.where(t >= 0, 3.0, 0.0) + rng.normal(0, 0.1, t.size)
    smp = pd.DataFrame(dict(stage='orn', fly=np.repeat(['a', 'b'], 2000), t=t, value=v, responder=t > -0.5))
    c = M.pooled_course(smp)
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


def test_scale_to_record_keeps_each_flys_record_scale():
    cols = pd.MultiIndex.from_tuples([('d1', 1, 'A'), ('d1', 1, 'B'), ('d2', 1, 'A')], names=['date', 'fly_num', 'roi'])
    rec = pd.DataFrame([[1.0, 2.0, -4.0], [0.5, 0.0, 1.0]], columns=cols)
    win = rec * 0.5
    out = M.scale_to_record(win, rec)
    # fly maxima 2 and 4, their mean 3: factors 1.5 and 0.75, the same as the record's own
    assert np.allclose(out.to_numpy(), win.to_numpy() * np.array([1.5, 1.5, 0.75]))
    # the record scaled: each fly's largest absolute value the mean of the flies' (3)
    r = np.abs(M.scale_to_record(rec, rec).to_numpy())
    assert r[:, :2].max() == pytest.approx(3.0) and r[:, 2].max() == pytest.approx(3.0)
    # a window's fall common to a fly's glomeruli survives (the path's own per-window scaling would undo it)
    assert np.allclose(out.to_numpy(), 0.5 * M.scale_to_record(rec, rec).to_numpy())
    # a fly the record lacks: NaN
    other = pd.DataFrame([[1.0]], columns=pd.MultiIndex.from_tuples([('d3', 1, 'A')], names=cols.names))
    assert np.isnan(M.scale_to_record(other, rec).to_numpy()).all()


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


def test_run_read_refuses_the_imposed_arm():
    with pytest.raises(NotImplementedError):
        M.run_read(dict(tag='x', base='A1', wiring='real', imposed=True, kind='read'), None)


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


def test_read_flies_takes_the_readable_ones(tmp_path, monkeypatch):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    pd.DataFrame(dict(stage=['orn', 'orn', 'pn_dendrite', 'pn_dendrite'], fly=['b', 'a', 'c', 'd'],
                      readable=[True, True, False, True], readable_per_pair=[True, True, True, True])).to_csv(
        tmp_path / 'inventory_flies.csv', index=False)
    assert M.read_flies('orn') == ['a', 'b']
    assert M.read_flies('pn_dendrite') == ['d']
    assert M.read_flies('pn_dendrite', 'readable_per_pair') == ['c', 'd']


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

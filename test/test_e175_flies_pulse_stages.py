"""Tests of experiments/E175_flies_pulse_stages.py (E175, the megamat stages and the APL16 somata at the flies'
pulses, window by window) on planted values: the windows and pulses, the constants taken from E80 and E82, the arms
table and the reads' order and tags, the window-argument path of E90's `stage_units`, the chunked window means
against whole-window means on a planted simulation (and E134's reader beside), the record's substitution, the window
and kernel views of a saved run, the spike statistics and step 0's level, the lock's checks and refusals, E173's lock
check, the targets' override of E136's `read_targets`, the claims, a lane's restart exit, and the classes. No model is
built or run."""
import contextlib
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E175_flies_pulse_stages as M


# ---------------------------------------------------------------------------
# the windows and the pulses

def test_e173_windows_as_its_entry_names_them():
    assert M.E173_WINDOWS == {'onset': (0.0, 0.5), 'early': (0.5, 1.0), 'mid': (1.0, 2.0), 'late': (2.0, 3.0),
                              'remy': (0.5, 2.5), 'record': (0.5, 3.0)}
    assert M.PULSES == {'megamat': 3.0, 'apl16': 2.0, 'validation2': 3.0, 'mixtures': 3.0}
    # window names become file names and stage keys '<stage>_<window>_win': no '_', ASCII only
    for w in list(M.E173_WINDOWS) + [M.LAB, M.PULSE_WINDOW_NAME]:
        assert '_' not in w and w.isascii() and w.isalnum()


def test_windows_for_each_pulse():
    win, rec = M.windows_for('megamat')
    assert list(win) == ['onset', 'early', 'mid', 'late', 'remy', 'record', 'lab']
    assert win['lab'] == (0.0, 3.0)
    assert rec == {'pn': 'lab', 'bouton': 'record', 'claw': 'record', 'apl': 'record'}
    win, rec = M.windows_for('apl16')
    assert list(win) == ['onset', 'early', 'mid', 'pulse', 'lab']
    assert win['pulse'] == (0.5, 2.0) and win['lab'] == (0.0, 2.0)
    assert rec == {'pn': 'lab', 'bouton': 'pulse', 'claw': 'pulse', 'apl': 'pulse'}
    # the identity pulse: the onset window only, then the 'pulse' window and the lab window clipped to 0.5 s
    win, rec = M.windows_for('megamat', 0.5)
    assert win == {'onset': (0.0, 0.5), 'lab': (0.0, 0.5)} and rec['claw'] == 'onset'
    assert M.timing_kws(3.0) == dict(time_stim_end=3.0, time_end=3.25)


def test_constants_are_e80s_and_e82s():
    from experiments import E80_pulse as E80P
    from experiments import E82_protocol_runs as E82R
    assert M.TAIL == E80P.TAIL and M.IDENTITY_PULSE == E80P.IDENTITY_PULSE and M.KC_SPIKING_KEYS == E80P.KC_SPIKING
    for p in (0.5, 2.0, 3.0):
        assert M.timing_kws(p) == E80P.timing_kws(p)
    assert tuple(M.ADAPTATIONS[f'dep{p:g}'].kwargs()['bouton_ves_p'] for p in E82R.B3_VES_P) == E82R.B3_VES_P
    assert {a.kwargs()['bouton_tau_r'] for n, a in M.ADAPTATIONS.items() if n.startswith('dep')} == {E82R.B3_TAU_R}
    assert M.ADAPTATIONS['ceil3'].kwargs()['kc_adapt_tau'] == 3.0 == E82R.B6_TAU
    try:
        from experiments import E82_flies_protocol as E82F
    except FileNotFoundError:
        pytest.skip('the shared directory is not mounted (E82_flies_protocol reads it at import)')
    assert M.SOMA_KERNEL == E82F.PRIMARY and M.SOMA_KERNEL_WINDOW == E82F.WINDOW and M.LATE_AFTER == E82F.LATE


def test_ceiling_is_e82s_b2_fit0_tau3_where_its_record_is_on_hand():
    from kcq import harness as H
    try:
        p = H.results_dir('E82_flies_protocol') / 'runs_params.json'
    except FileNotFoundError:
        pytest.skip('the shared directory is not mounted')
    if not p.exists():
        pytest.skip("E82's runs_params.json is not on hand")
    rec = json.loads(p.read_text())
    kws = rec['B2_fit0_tau3']['model_kws']
    assert {k: kws[k] for k in M.KC_SPIKING_KEYS} == M.ADAPTATIONS['ceil3'].kwargs()
    for p_ in (0.01, 0.03):
        k3 = rec[f'B3_C2_ves{p_:g}']['model_kws']
        assert {k: k3[k] for k in ('bouton_ves_p', 'bouton_tau_r')} == M.ADAPTATIONS[f'dep{p_:g}'].kwargs()


# ---------------------------------------------------------------------------
# the arms and the reads

def test_arms_table():
    names = [a.name for a in M.ARMS]
    assert names == ['family', 'calyx1000', 'fitted', 'family-dep0.01', 'family-dep0.03', 'family-ceil3',
                     'calyx1000-dep0.01', 'calyx1000-dep0.03', 'calyx1000-ceil3']
    for a in M.ARMS:
        assert '_' not in a.name and a.base in M.BASES and (a.adaptation == '' or a.adaptation in M.ADAPTATIONS)
        assert a.kwargs() == (M.ADAPTATIONS[a.adaptation].kwargs() if a.adaptation else {})
    assert {a.base for a in M.ARMS if a.adaptation} == set(M.ADAPTED_BASES) == {'family', 'calyx1000'}
    assert M.BASES['calyx1000'].setting == ('F', 1000.0) and M.BASES['fitted'].e136_arm == 'A1'
    assert M.BASES['family'].e136_arm == 'family'
    t = M.arms_table()
    assert [r['name'] for r in t] == names and t[5]['kws']['kc_adapt_inc'] == pytest.approx(0.1114, abs=1e-4)
    # an arm is data: another experiment's option passes through as its kwargs
    a = M.Arm('family-accom', 'family', 'accom', (('kc_accom_k', 0.5),), 'planted')
    assert a.kwargs() == {'kc_accom_k': 0.5}


def test_planned_reads_order_and_tags():
    from experiments import E136_stage_population_fit as F
    m = M.planned_reads('M')
    assert len(m) == 72 and len(M.planned_reads('Y')) == 72
    assert [p.wiring for p in m[:4]] == list(F.T_WIRINGS) and {p.wiring for p in m[:36]} == set(F.T_WIRINGS)
    assert {p.wiring for p in m[36:]} == set(F.S_WIRINGS) and m[0].arm == 'family' and m[4].arm == 'calyx1000'
    tags = [M.read_tag(p) for p in m + M.planned_reads('Y')]
    assert len(set(tags)) == 144 and tags[0] == 'family_megamat_P3'
    assert M.parse_tag('family-dep0.01_apl16_M2') == M.ReadPt('family-dep0.01', 'apl16', 'M2')
    p = M.planned_reads('P', ['family', 'fitted'])
    assert len(p) == 32 and {x.panel for x in p} == {'validation2', 'mixtures'}
    with pytest.raises(ValueError):
        M.read_tag(M.ReadPt('family_x', 'megamat', 'P3'))
    with pytest.raises(ValueError):
        M.read_tag(M.ReadPt('family', 'megamat', 'Q9'))


def test_variant_names():
    n = M.variant_name('calyx1000-ceil3', 'late')
    assert n == 'E175:calyx1000-ceil3@late' and M.parse_variant_name(n) == ('calyx1000-ceil3', 'late')
    with pytest.raises(ValueError):
        M.parse_variant_name('F_inhadd1000')


# ---------------------------------------------------------------------------
# the stages over windows

def test_stage_units_window_argument():
    from experiments import E90_model_stages as E90
    idx = pd.Index(['b1', 'b2'])
    st = {'bouton_win': pd.DataFrame({'2h @ -3': [3.0, 5.0]}, index=idx),
          'bouton_late_win': pd.DataFrame({'2h @ -3': [1.0, 2.0]}, index=idx),
          'bouton_pre': pd.DataFrame({'2h @ -3': [0.5, 0.5]}, index=idx)}
    a = E90.stage_units(st, 'bouton')
    b = E90.stage_units(st, 'bouton', 'late')
    assert list(a.columns) == ['2h'] and a['2h'].tolist() == [2.5, 4.5] and b['2h'].tolist() == [0.5, 1.5]
    with pytest.raises(KeyError):
        E90.stage_units(st, 'bouton', 'mid')


def _planted_sim(monkeypatch, n_gl=3, n_b=4, n_claw=6, n_odor=2, t_end=3.25, seed=0):
    """A planted simulation's variables (olfsysm's layout: odor-major PN / bouton / APL arrays) with pyolfsysm's
    get_sim_var returning them."""
    rng = np.random.default_rng(seed)
    dt = 0.0005
    t0 = -2.0
    n = int(round((t_end - t0) / dt))
    pn = rng.random((n_odor, n_gl, n))
    btn = rng.random((n_odor, n_b, n))
    inh = rng.random((n_odor, 1, n)) * 0.3
    W = pd.DataFrame((rng.random((n_claw, n_b)) > 0.6).astype(float),
                     index=pd.MultiIndex.from_tuples([(k // 2, k % 2) for k in range(n_claw)], names=['kc_id', 'claw']),
                     columns=pd.MultiIndex.from_tuples([(f'g{j % n_gl}', j) for j in range(n_b)],
                                                       names=['glomerulus', 'bouton']))
    wk = rng.random(n_claw)
    mp = types.SimpleNamespace(time_dt=dt, time_pre_start=t0, time_start=-0.5, time_end=t_end)
    rv = types.SimpleNamespace(orn=types.SimpleNamespace(sims=[np.zeros((1, n))]),
                               pn=types.SimpleNamespace(pn_sims=pn, bouton_sims=btn),
                               kc=types.SimpleNamespace(inh_sims=inh, wAPLKC=wk))
    import pyolfsysm.mb_model as MB
    monkeypatch.setattr(MB, 'get_sim_var', lambda obj, name: getattr(obj, name))
    gl = [f'g{j}' for j in range(n_gl)]
    return mp, rv, W, np.arange(n_odor)[::-1].copy(), [f'o{j}' for j in range(n_odor)], gl


def test_window_means_against_whole_window_means(monkeypatch):
    from experiments import E90_model_stages as E90
    mp, rv, W, order, odors, gl = _planted_sim(monkeypatch)
    win, _ = M.windows_for('megamat')
    got = M.window_means(mp, rv, W, order, odors, gl, ('pn', 'bouton', 'claw'), win, chunk=37)
    t = E90.step_times(mp, rv)
    Wm = W.to_numpy()
    for w, x in win.items():
        ix = E90._windows(t, x)['win']
        for j, o in enumerate(odors):
            i = order[j]
            assert np.array_equal(got[f'pn_{w}_win'][o].to_numpy(), rv.pn.pn_sims[i][:, ix].mean(axis=1))
            b = rv.pn.bouton_sims[i][:, ix]
            assert np.array_equal(got[f'bouton_{w}_win'][o].to_numpy(), b.mean(axis=1))
            whole = E90.claw_inputs(Wm, b, rv.kc.inh_sims[i].ravel()[ix - 1], rv.kc.wAPLKC).mean(axis=1)
            assert np.allclose(got[f'claw_{w}_win'][o].to_numpy(), whole, rtol=1e-12, atol=1e-12)
            assert got['apl_windows'].loc[o, w] == pytest.approx(rv.kc.inh_sims[i].ravel()[ix].mean())
    assert got['claw_late_win'].index.equals(W.index) and got['bouton_late_win'].index.equals(W.columns)
    assert list(got['pn_late_win'].index) == gl
    # a window the simulation does not reach is refused
    with pytest.raises(RuntimeError):
        M.window_means(mp, rv, W, order, odors, gl, ('pn',), {'far': (4.0, 5.0)})


def test_read_window_stages_record_and_e134s_reading(monkeypatch):
    from experiments import E134_population_baseline as B
    mp, rv, W, order, odors, gl = _planted_sim(monkeypatch, t_end=0.75)
    stages = ('pn', 'bouton', 'claw')
    base = B.read_model_stages(mp, rv, W, order, odors, gl, stages)
    # empty windows and record: E134's reading exactly
    same = M.read_window_stages(mp, rv, W, order, odors, gl, stages, {}, {})
    assert set(same) == set(base) and all(np.array_equal(same[k].to_numpy(), base[k].to_numpy()) for k in base)
    # the onset window by chunked sums within rounding of E134's 0.5 s window
    st = M.read_window_stages(mp, rv, W, order, odors, gl, stages, {'onset': (0.0, 0.5)}, {})
    for s in stages:
        assert np.array_equal(st[f'{s}_win'].to_numpy(), base[f'{s}_win'].to_numpy())
        assert M._rel_diff(st[f'{s}_onset_win'], st[f'{s}_win']) <= M.WINDOW_TOL
    mp, rv, W, order, odors, gl = _planted_sim(monkeypatch)
    win, rec = M.windows_for('megamat')
    st = M.read_window_stages(mp, rv, W, order, odors, gl, stages, win, rec)
    assert np.array_equal(st['pn_win'].to_numpy(), st['pn_lab_win'].to_numpy())
    assert np.array_equal(st['claw_win'].to_numpy(), st['claw_record_win'].to_numpy())
    assert np.array_equal(st['apl']['win'].to_numpy(), st['apl']['record'].to_numpy())
    assert {'pre', 'pre_settled', 'onset', 'late'} <= set(st['apl'].columns)
    with pytest.raises(ValueError):
        M.read_window_stages(mp, rv, W, order, odors, gl, stages, {}, {'pn': 'lab'})


def _planted_run(windows=('early', 'late')):
    from kcq import stage_readings as R
    idx = pd.MultiIndex.from_tuples([(0, 0), (0, 1), (1, 0)], names=['kc_id', 'claw'])
    conds = {}
    for c in ('on', 'off'):
        st = {'claw_win': pd.DataFrame({'2h': [1.0, 2.0, 3.0]}, index=idx),
              'claw_pre': pd.DataFrame({'2h': [0.0, 0.0, 0.0]}, index=idx),
              'bouton_win': pd.DataFrame({'2h': [1.0]}), 'bouton_pre': pd.DataFrame({'2h': [0.0]}),
              'pn_win': pd.DataFrame({'2h': [7.0]}), 'pn_pre': pd.DataFrame({'2h': [0.0]}),
              'responses': pd.DataFrame({'2h': [1.0, 0.0]}), 'spike_counts': pd.DataFrame({'2h': [3.0, 1.0]})}
        for k, w in enumerate(windows):
            st[f'claw_{w}_win'] = st['claw_win'] * (k + 2)
            st[f'bouton_{w}_win'] = st['bouton_win'] * (k + 2)
            st[f'pn_{w}_win'] = st['pn_win'] * (k + 2)
        conds[c] = st
    return R.SavedRun(source='E134:step3', tag='family_megamat_P3', model='C2', wiring='P3', input_panel='megamat',
                      conditions=conds, meta={'kc_of_claw': np.array([0, 0, 1])}, info=dict(windows={}))


def test_window_view_and_kernel_view():
    run = _planted_run()
    v = M.window_view(run, 'late')
    assert v.conditions['on']['claw_win'].equals(run.conditions['on']['claw_late_win'])
    assert v.conditions['off']['bouton_win'].equals(run.conditions['off']['bouton_late_win'])
    assert v.conditions['on']['pn_win'].equals(run.conditions['on']['pn_win'])     # the PN dendrites stay
    assert run.conditions['on']['claw_win']['2h'].tolist() == [1.0, 2.0, 3.0]       # the run itself unchanged
    assert v.info['window_read'] == 'late'
    with pytest.raises(KeyError):
        M.window_view(run, 'mid')
    sp = pd.DataFrame(dict(kc=[0, 0, 0, 1], odor=[0, 0, 0, 0], step=[1, 2, 3, 4], time_s=[0.1, 0.2, 2.5, 0.3]))
    k = M.kernel_view(run, {'on': sp, 'off': sp})
    from kcq import harness as H
    want = H.kernel_weighted_counts(sp, run.conditions['on']['spike_counts'].index,
                                    run.conditions['on']['spike_counts'].columns, *M.SOMA_KERNEL,
                                    window=M.SOMA_KERNEL_WINDOW)
    assert k.conditions['on']['spike_counts'].equals(want)
    assert k.conditions['on']['responses'].equals(run.conditions['on']['responses'])


# ---------------------------------------------------------------------------
# spikes and step 0's level

def test_spike_summary():
    counts = pd.DataFrame({'a': [3.0, 0.0], 'b': [1.0, 12.0]})
    resp = (counts >= 2).astype(float)
    sp = pd.DataFrame(dict(kc=[0, 0, 0, 1] + [1] * 12, odor=[0, 0, 0, 1] + [1] * 12,
                           time_s=[0.1, 0.6, 2.1, 0.2] + list(np.linspace(0.0, 2.2, 12))))
    s = M.spike_summary(counts, resp, sp, 2.0)
    assert s['n_spikes'] == 16 and s['max_count'] == 12 and s['n_count_10plus'] == 1 and s['rate'] == 0.5
    late = 2 + int((np.linspace(0.0, 2.2, 12) > 0.5).sum())
    assert s['n_late'] == late and s['late_share'] == pytest.approx(late / 16)
    assert s['after_pulse_share'] == pytest.approx((1 + int((np.linspace(0.0, 2.2, 12) > 2.0).sum())) / 16)
    assert s['max_late_count'] == int((np.linspace(0.0, 2.2, 12) > 0.5).sum())
    with pytest.raises(RuntimeError):
        M.spike_summary(counts, resp, sp.iloc[:-1], 2.0)
    assert 'late_share' not in M.spike_summary(counts, resp, None, 2.0)


def test_bound_level_by_its_rule():
    rows = [dict(source='E82', wiring=w, pulse=p, condition=c, max_count=m)
            for w, m0 in zip(M.STEP0_E82, (79, 69, 72, 68)) for p, m1 in ((0.5, m0), (2.0, 3 * m0))
            for c, m in (('off', m1), ('on', m1 // 2))]
    df = pd.DataFrame(rows)
    assert M.bound_level(df) == 79
    with pytest.raises(RuntimeError):
        M.bound_level(df[df.wiring != 'M1'])


# ---------------------------------------------------------------------------
# the lock

def _planted_lock():
    from experiments import E136_stage_population_fit as F
    rec = dict(windows=dict(e173={k: list(v) for k, v in M.E173_WINDOWS.items()},
                            pn_lab=dict(window=list(M.PN_LAB_WINDOW))),
               pulses=dict(M.PULSES), arms=json.loads(json.dumps(M._jsonable(M.arms_table()))),
               classes=dict(pulse_moves_a_stage=dict(min_wirings=M.MOVE_MIN_WIRINGS, bar=M.STAGE_ERROR_BAR),
                            adaptation_is_free=dict(bar=M.FREE_BAR),
                            bounds_the_late_firing=dict(factor=M.LATE_SHARE_FACTOR, level=79)),
               open_points=[dict(p) for p in M.OPEN_POINTS], wirings=dict(T=list(F.T_WIRINGS)), host='x', time='t')
    rec['sha256'] = M._lock_sha(rec)
    return rec


def test_lock_sha256_and_its_checks(tmp_path):
    lock = _planted_lock()
    M.check_lock_constants(lock)
    # the sha256 is of the contents, without the host and time
    assert M._lock_sha(dict(lock, host='y', time='u')) == lock['sha256']
    assert M._lock_sha(dict(lock, pulses=dict(lock['pulses'], megamat=2.0))) != lock['sha256']
    for change in (dict(pulses=dict(M.PULSES, megamat=2.0)),
                   dict(windows=dict(lock['windows'], e173=dict(lock['windows']['e173'], late=[2.0, 2.5]))),
                   dict(arms=lock['arms'][:-1]), dict(open_points=lock['open_points'][:-1]),
                   dict(classes=dict(lock['classes'], adaptation_is_free=dict(bar=0.03)))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    # refusals: no copy; a copy that is not committed
    with pytest.raises(PermissionError):
        M.require_lock(copy=tmp_path / 'none.json', shared=tmp_path / 'none.json')
    p = tmp_path / 'E175_lock.json'
    p.write_text(json.dumps(lock))
    with pytest.raises(PermissionError):
        M.require_lock(copy=p, shared=p)


def test_lock_z_and_e173_lock_check(tmp_path):
    lock = dict(bases=dict(calyx1000=dict(z=dict(aplpn=0.0, kckc=0.0, inhadd=3.46, inhsc=0.0))))
    assert M.lock_z(lock, 'calyx1000') == dict(aplpn=0.0, kckc=0.0, inhadd=3.46, inhsc=0.0)
    assert M.e173_lock_check(tmp_path / 'absent.json')['status'] == 'absent'
    p = tmp_path / 'E173_lock.json'
    p.write_text(json.dumps(dict(definitions=dict(windows={k: list(v) for k, v in M.E173_WINDOWS.items()}))))
    r = M.e173_lock_check(p)
    assert r['status'] == 'agree' and r['at'] == '/definitions/windows' and not r['missing']
    p.write_text(json.dumps(dict(w=dict(early=[0.5, 1.0], mid=[1.0, 2.0], late=[2.0, 3.25]))))
    r = M.e173_lock_check(p)
    assert r['status'] == 'differ' and r['differ'] == {'late': [[2.0, 3.0], [2.0, 3.25]]}
    assert set(r['missing']) == {'onset', 'remy', 'record'}
    p.write_text(json.dumps(dict(nothing=1)))
    assert M.e173_lock_check(p)['status'] == 'no windows found'
    # E173's own form: {name: {seconds: [start, end], ...}}
    p.write_text(json.dumps(dict(windows={k: dict(seconds=list(v), frames=[]) for k, v in M.E173_WINDOWS.items()})))
    assert M.e173_lock_check(p)['status'] == 'agree'
    # and E173's committed lock, where it is in this checkout
    from kcq import harness as H
    if (H.HERE / 'experiments' / 'E173_lock.json').exists():
        assert M.e173_lock_check()['status'] == 'agree'


def test_e173_fall_intervals(tmp_path):
    p = tmp_path / 'part_change_summary.csv'
    assert M.e173_fall_intervals(p) is None
    rows = [dict(criterion='stage', part='rate', r=0.5), dict(criterion='stage', stage='pn_bouton', late_over_early=0.7,
                                                                lo=0.6, hi=0.8),
            dict(criterion='stage', stage='kc_claw', late_over_early=0.5, lo=0.4, hi=0.6),
            dict(criterion='matched', stage='kc_claw', late_over_early=0.9, lo=0.8, hi=1.0)]
    pd.DataFrame(rows).to_csv(p, index=False)
    assert M.e173_fall_intervals(p) == {'pn_bouton': dict(lo=0.6, hi=0.8), 'kc_claw': dict(lo=0.4, hi=0.6)}
    # the flies' own range, where E173's summary gives it
    rows[1].update(fly_min=0.55, fly_max=0.9)
    rows[2].update(fly_min=0.35, fly_max=0.65)
    pd.DataFrame(rows).to_csv(p, index=False)
    assert M.e173_fall_intervals(p) == {'pn_bouton': dict(lo=0.6, hi=0.8, fly_min=0.55, fly_max=0.9),
                                        'kc_claw': dict(lo=0.4, hi=0.6, fly_min=0.35, fly_max=0.65)}
    pd.DataFrame(rows[:2]).to_csv(p, index=False)
    assert M.e173_fall_intervals(p) is None
    # E173's summary as written (outcome (c)), where it is on hand
    from kcq import harness as H
    try:
        q = H.shared_dir() / 'results' / M.E173 / M.E173_CHANGE_SUMMARY
    except FileNotFoundError:
        return
    if q.exists():
        iv = M.e173_fall_intervals(q)
        assert iv['pn_bouton']['lo'] < 0.68 < iv['pn_bouton']['hi'] and iv['kc_claw']['lo'] < 0.51 < iv['kc_claw']['hi']
        assert {'fly_min', 'fly_max'} <= set(iv['kc_claw'])


def test_base_records():
    from experiments import E139_normalization_ladder as E139
    assert M.base_z('family') == {} and M.base_z('calyx1000') == E139.point_z('F', 1000.0)
    r = M.base_record('calyx1000', M.base_z('calyx1000'))
    assert r['pn_kws']['pn_inhadd'] == pytest.approx(1000.0) and r['factors']['aplpn'] == 1.0
    assert M.base_record('family', {})['pn_kws'] == {}


# ---------------------------------------------------------------------------
# the hold's targets, the claims and the lanes

def test_targets_of(monkeypatch):
    from experiments import E83_cross_wiring_fit as E83
    monkeypatch.setattr(E83, 'saved_fit', lambda w: dict(saved=dict(on=(pd.DataFrame(np.zeros((10, 2))),))))
    assert M.targets_of('P3', 17, (60, 30)) == (60, 30, 60 / 170, 30 / 170)


def test_hold_at_takes_targets():
    import inspect
    from experiments import E136_stage_population_fit as F
    assert 'targets' in inspect.signature(F.hold_at).parameters


def test_claims_and_read(monkeypatch, tmp_path):
    from experiments import E134_population_baseline as B
    ctx = M.Ctx('E175_flies_pulse_stages', M.SCRIPT, tmp_path, (tmp_path / 'read',), 'abc')
    pt = M.ReadPt('family', 'megamat', 'P3')
    calls = []
    monkeypatch.setattr(M, 'simulate_read', lambda arm, panel, wiring, z, label='': calls.append((arm.name, z)) or {})
    monkeypatch.setattr(M, 'save_read', lambda pt, arm, z, rr, lane, ctx: dict(
        tag=M.read_tag(pt), seconds=1.0, peak_rss_gb=1.0, hold_n_sims=2))
    row = M.read(pt, 'viki', ctx, {}, log=lambda *a: None)
    assert row['tag'] == 'family_megamat_P3' and calls == [('family', {})]
    claim = json.loads((tmp_path / 'claims' / 'family_megamat_P3' / 'claim.json').read_text())
    assert claim['lane'] == 'viki'
    # claimed: skipped; done: skipped
    assert M.read(pt, 'viki-2', ctx, {}, log=lambda *a: None) is None
    assert M.read(M.ReadPt('fitted', 'megamat', 'P3'), 'viki', ctx, {}, done={'fitted_megamat_P3'}) is None
    # a failure releases the claim
    def boom(*a, **k):
        raise RuntimeError('planted')
    monkeypatch.setattr(M, 'simulate_read', boom)
    with pytest.raises(RuntimeError):
        M.read(M.ReadPt('calyx1000', 'apl16', 'M2'), 'viki', ctx, {})
    assert not (tmp_path / 'claims' / 'calyx1000_apl16_M2').exists()
    assert B.claim('calyx1000_apl16_M2', 'other', root=tmp_path)


def test_lane_exits_for_its_memory(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda: dict(sha256='abc', bases={b: dict(z={}) for b in M.BASES}))
    monkeypatch.setattr(M, 'require_rulings', lambda lock=None: dict(sha256='r'))
    monkeypatch.setattr(M, 'lane_code_state', lambda: dict(digest='d' * 64))
    asked = []
    monkeypatch.setattr(M, 'require_identity', lambda lock, state=None: asked.append(state['digest']) or
                        dict(exact=True))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])
    got, digests = [], set()
    monkeypatch.setattr(M, 'read', lambda pt, lane, ctx, z, **k: digests.add(ctx.code_digest) or
                        got.append(M.read_tag(pt)) or dict(tag=M.read_tag(pt)))
    monkeypatch.setattr(M, 'rss_gb', lambda: 3.0)
    assert M.part_lane('Y', 'viki', max_rss_gb=20.0, log=lambda *a: None) == 72
    assert got[0] == 'family_apl16_P3'
    # part I made again is asked for the code state the lane runs, and every read is given its digest
    assert asked == ['d' * 64] and digests == {'d' * 64}
    got.clear()
    monkeypatch.setattr(M, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('M', 'viki', reverse=True, max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == M.EXIT_RESTART and got == ['calyx1000-ceil3_megamat_M1']
    # part P with no arm from the score reads nothing
    assert M.part_lane('P', 'viki', log=lambda *a: None) == 0


def test_lanes_and_score_refuse_without_the_rulings(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'require_lock', lambda: dict(sha256='abc', bases={b: dict(z={}) for b in M.BASES},
                                                        classes=dict(bounds_the_late_firing=dict(level=79))))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E175_rulings.json')
    with pytest.raises(PermissionError, match='no rulings record'):
        M.part_lane('M', 'viki', log=lambda *a: None)
    with pytest.raises(PermissionError, match='no rulings record'):
        M.part_score(log=lambda *a: None)


# ---------------------------------------------------------------------------
# the classes

def _vals(stage, d):
    return {w: dict(stage=stage[i], pn_dendrite=d[i], pn_bouton=0.0, kc_claw=0.0, kc_soma=0.0)
            for i, w in enumerate(('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3'))}


def test_pulse_moves():
    stages = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
    twin = _vals([1.0] * 8, [1.0] * 8)
    spreads = dict(stage=0.04, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.05)
    # the stage error up by 0.03 on 6 of 8 (beyond the bar), the dendrites up by 0.06 on 5 only
    arm = _vals([1.03] * 6 + [1.0, 1.0], [1.06] * 5 + [1.0] * 3)
    r = M.pulse_moves(arm, twin, spreads, stages)
    assert r['stage']['moves'] and r['stage']['sign'] == '+' and r['stage']['n_up'] == 6
    assert not r['pn_dendrite']['moves'] and r['moved'] == ['stage']
    # mixed signs do not move
    arm = _vals([1.03] * 4 + [0.97] * 4, [1.0] * 8)
    assert M.pulse_moves(arm, twin, spreads, stages)['moved'] == []
    arm = _vals([1.0] * 8, [0.9] * 7 + [1.2])
    r = M.pulse_moves(arm, twin, spreads, stages)
    assert r['pn_dendrite']['moves'] and r['pn_dendrite']['sign'] == '-'


def test_outcome_letters():
    assert M.outcome_letter(False, None, None) == 'z'
    assert M.outcome_letter(True, None, True) is None and M.outcome_letter(True, False, None) is None
    assert M.outcome_letter(True, False, True) == 'a' and M.outcome_letter(True, True, True) == 'b'
    assert M.outcome_letter(True, True, False) == 'c' and M.outcome_letter(True, False, False) == 'c'
    assert set(M.OUTCOMES) == set('zabcde')


# ---------------------------------------------------------------------------
# the rulings' edits 1 and 2 (notes/E175_rulings.md, "The edits", item 3), on planted folders

D1, D2 = 'a' * 64, 'b' * 64


def _again_record(digest=D1, lock='L1', complete=True, exact=True, state_digest=None):
    return dict(part='identity again', lock_sha256=lock, complete=complete, exact=exact, failed=[] if exact else [
        dict(check='e134_held', wiring='P3', item='on spike_counts')], code_state=dict(
        digest=digest if state_digest is None else state_digest, files={}, olfsysm_source_sha256='x'),
        host='viki', time='2026-12-10 13:00')


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """results/ (out_dir), the repository's copy of the rulings, the shared directory's note, the committed lock
    ('L1'), the code state (D1), step 0's files and part I's first record: all planted."""
    res, repo, shared = tmp_path / 'results', tmp_path / 'repo', tmp_path / 'shared'
    for d in (res, repo, shared / 'notes'):
        d.mkdir(parents=True)
    monkeypatch.setattr(M, 'out_dir', lambda: res)
    monkeypatch.setattr(M, 'RULINGS_COPY', repo / 'E175_rulings.json')
    monkeypatch.setattr(M, '_shared', lambda *p: shared.joinpath(*p))
    monkeypatch.setattr(M, 'require_lock', lambda check=True, copy=None, shared=None: dict(sha256='L1'))
    state = dict(digest=D1, files={}, olfsysm_source_sha256='x')
    monkeypatch.setattr(M, 'code_state', lambda *a, **k: dict(state))
    for n in ('step0.json', 'step0_spikes.csv', 'step0_stages.csv', 'identity.csv', 'provenance_identity.json'):
        (res / n).write_text(f'planted {n}\n')
    (res / 'identity.json').write_text(json.dumps(dict(lock_sha256='L1', complete=True, exact=True)))
    return types.SimpleNamespace(res=res, repo=repo, shared=shared, note=shared / 'notes' / 'E175_rulings.md',
                                 state=state)


def _plant_again(res, **k):
    rec = _again_record(**k)
    d = rec['code_state']['digest'] if k.get('state_digest') is None else k.get('digest', D1)
    (res / f'identity_again_{d[:12]}.json').write_text(json.dumps(rec))
    (res / f'identity_again_{d[:12]}.csv').write_text('check,wiring,item,differ\n')
    return rec


def test_rulings_rule_on_every_open_point():
    assert {p['id'] for p in M.OPEN_POINTS} <= set(M.RULINGS['points'])
    M.check_points(M.RULINGS)
    for drop in [p['id'] for p in M.OPEN_POINTS]:
        with pytest.raises(PermissionError, match=drop):
            M.check_points(dict(M.RULINGS, points={k: v for k, v in M.RULINGS['points'].items() if k != drop}))
    with pytest.raises(PermissionError):
        M.check_points(dict(M.RULINGS, points=dict(M.RULINGS['points'], other='planted')))
    with pytest.raises(PermissionError):
        M.check_points(None)
    # the record as ruled: its planner, the note and the lock it stands beside
    assert M.RULINGS_NOTES == ('notes/E175_rulings.md',) and M.RULINGS_COPY.name == 'E175_rulings.json'
    assert 'claude-fable-5-2' in M.RULINGS_PLANNER and '72943f0dbd0b' in M.RULINGS['lock']
    assert set(M.RULINGS) == {'source', 'lock', 'entry', 'seen', 'points', 'departures'}


def test_make_rulings_record(planted, monkeypatch):
    # without the ruling's note
    with pytest.raises(PermissionError, match='note'):
        M.make_rulings_record(log=lambda *a: None)
    planted.note.write_text('# E175: rulings\n')
    # without part I made again for the code as it stands; with one not complete, of another lock, not exact
    with pytest.raises(PermissionError, match='--again'):
        M.make_rulings_record(log=lambda *a: None)
    for k, err in ((dict(complete=False), PermissionError), (dict(lock='L2'), PermissionError),
                   (dict(exact=False), RuntimeError)):
        _plant_again(planted.res, **k)
        with pytest.raises(err):
            M.make_rulings_record(log=lambda *a: None)
    again = _plant_again(planted.res)
    rec = M.make_rulings_record(log=lambda *a: None)
    shared = planted.res / M.RULINGS_NAME
    assert M.RULINGS_COPY.read_bytes() == shared.read_bytes()
    assert rec['rulings'] == json.loads(json.dumps(M._jsonable(M.RULINGS))) and rec['lock_sha256'] == 'L1'
    assert rec['planner'] == M.RULINGS_PLANNER and rec['ruled'] == M.RULED
    assert rec['notes_sha256'] == {'notes/E175_rulings.md': M._sha256_file(planted.note)}
    assert set(rec['files_sha256']) == {'step0.json', 'step0_spikes.csv', 'step0_stages.csv', 'identity.json',
                                        'identity.csv'}
    assert rec['files_sha256']['identity.json'] == M._sha256_file(planted.res / 'identity.json')
    ia = rec['identity_again']
    assert ia['code_digest'] == D1 and ia['exact'] and ia['json'] == f'identity_again_{D1[:12]}.json'
    assert ia['json_sha256'] == M._sha256_file(planted.res / ia['json']) and again['exact']
    assert 'queue_commit' in rec['commits']
    # the same bytes twice (another commit, host or time does not make another record)
    first = M.RULINGS_COPY.read_bytes()
    monkeypatch.setattr(M, '_commits', lambda: dict(queue_commit='planted', queue_dirty=False))
    M.make_rulings_record(log=lambda *a: None)
    assert M.RULINGS_COPY.read_bytes() == first == shared.read_bytes()
    # the shared copy missing beside the record: written with its bytes
    shared.unlink()
    M.make_rulings_record(log=lambda *a: None)
    assert shared.read_bytes() == first
    # a record that differs is not rewritten
    changed = dict(M.RULINGS, points=dict(M.RULINGS['points'], part_p_arms='planted'))
    monkeypatch.setattr(M, 'RULINGS', changed)
    with pytest.raises(RuntimeError, match='differs'):
        M.make_rulings_record(log=lambda *a: None)
    assert M.RULINGS_COPY.read_bytes() == first == shared.read_bytes()
    # nor are two copies that differ
    shared.write_text('{}\n')
    with pytest.raises(RuntimeError, match='differ'):
        M.make_rulings_record(log=lambda *a: None)


def test_require_rulings(planted, monkeypatch):
    from kcq import stage_readings as R
    with pytest.raises(PermissionError, match='no rulings record'):
        M.require_rulings()
    planted.note.write_text('# E175: rulings\n')
    _plant_again(planted.res)
    M.make_rulings_record(log=lambda *a: None)
    # not committed (the planted copy is not tracked by git)
    with pytest.raises(PermissionError, match='not committed'):
        M.require_rulings()
    monkeypatch.setattr(R, '_committed', lambda p: True)
    rec = M.require_rulings()
    assert rec['sha256'] == M._sha256_file(M.RULINGS_COPY) and rec['lock_sha256'] == 'L1'
    assert M.require_rulings(dict(sha256='L1'))['sha256'] == rec['sha256']
    # another lock
    with pytest.raises(ValueError, match='another lock'):
        M.require_rulings(dict(sha256='L2'))
    # a changed RULINGS, planner or ruling
    monkeypatch.setattr(M, 'RULINGS', dict(M.RULINGS, points=dict(M.RULINGS['points'], breadth='planted')))
    with pytest.raises(ValueError, match='RULINGS differ'):
        M.require_rulings()
    monkeypatch.undo()
    monkeypatch.setattr(R, '_committed', lambda p: True)
    for k, v in (('out_dir', lambda: planted.res), ('RULINGS_COPY', planted.repo / 'E175_rulings.json'),
                 ('require_lock', lambda **kw: dict(sha256='L1'))):
        monkeypatch.setattr(M, k, v)
    monkeypatch.setattr(M, 'RULINGS_PLANNER', 'planted')
    with pytest.raises(ValueError):
        M.require_rulings()
    monkeypatch.setattr(M, 'RULINGS_PLANNER', json.loads(M.RULINGS_COPY.read_text())['planner'])
    assert M.require_rulings()['lock_sha256'] == 'L1'
    # a shared copy that differs from the committed one
    (planted.res / M.RULINGS_NAME).write_text('{}\n')
    with pytest.raises(PermissionError, match='differs'):
        M.require_rulings()


def test_code_files_and_code_state(tmp_path):
    from kcq import harness as H
    lock = json.loads(M.LOCK_COPY.read_text())
    assert {v['path'] for v in lock['rests_on'].values()} <= set(M.CODE_FILES)
    assert M.CODE_FILES[0] == M.SCRIPT and len(set(M.CODE_FILES)) == len(M.CODE_FILES)
    assert {'experiments/E134_population_baseline.py', 'experiments/E77_input_screen.py',
            'experiments/E83_cross_wiring_fit.py', 'kcq/stage_readings.py'} <= set(M.CODE_FILES)
    assert all((H.HERE / f).exists() for f in M.CODE_FILES)
    # the digest changes with one byte of a file and with the build's hash, and with nothing else
    for n, t in (('a.py', 'x = 1\n'), ('b.json', '{}\n')):
        (tmp_path / n).write_text(t)
    files = ['a.py', 'b.json']
    s = M.code_state(files, tmp_path, build_sha256='build1')
    assert s == M.code_state(files, tmp_path, build_sha256='build1') and set(s['files']) == set(files)
    assert s['olfsysm_source_sha256'] == 'build1' and len(s['digest']) == 64
    (tmp_path / 'a.py').write_text('x = 2\n')
    s2 = M.code_state(files, tmp_path, build_sha256='build1')
    assert s2['digest'] != s['digest'] and s2['files']['b.json'] == s['files']['b.json']
    (tmp_path / 'a.py').write_text('x = 1\n')
    assert M.code_state(files, tmp_path, build_sha256='build1')['digest'] == s['digest']
    assert M.code_state(files, tmp_path, build_sha256='build2')['digest'] != s['digest']
    with pytest.raises(FileNotFoundError):
        M.code_state(['absent.py'], tmp_path, build_sha256='build1')
    # the repository's own state: CODE_FILES and the installed olfsysm's build
    from pyolfsysm.mb_model import olfsysm_build_info
    s = M.code_state()
    assert list(s['files']) == list(M.CODE_FILES)
    assert s['olfsysm_source_sha256'] == olfsysm_build_info()['source_sha256'] == M.olfsysm_source_sha256()
    assert M.identity_again_paths(s['digest'])[1].name == f"identity_again_{s['digest'][:12]}.json"


def test_lane_code_state_is_read_around_the_imports(monkeypatch):
    states = iter([dict(digest=D1), dict(digest=D1)])
    monkeypatch.setattr(M, 'code_state', lambda: next(states))
    imported = []
    monkeypatch.setattr(M, '_import_read_path', lambda: imported.append(1))
    assert M.lane_code_state()['digest'] == D1 and imported == [1]
    states = iter([dict(digest=D1), dict(digest=D2)])
    with pytest.raises(RuntimeError, match='changed'):
        M.lane_code_state()


def test_identity_again_leaves_the_first_files(planted, monkeypatch):
    from experiments import E136_stage_population_fit as F
    first = {n: (planted.res / n).read_bytes() for n in M.IDENTITY_FIRST}
    calls = []

    def e134(w, log=print):
        calls.append(w)
        return [dict(check='e134_held', wiring=w, against='planted', seconds=1.0, peak_rss_gb=11.0, item=i, value=None,
                     differ=0) for i in ('hold factors', 'on spike_counts')]

    def e90(log=print):
        calls.append('e90')
        return [dict(check='e90_b5', wiring='real', against='planted', seconds=1.0, peak_rss_gb=17.0,
                     item='on spike_counts', value=None, differ=0)]

    monkeypatch.setattr(M, 'identity_e134', e134)
    monkeypatch.setattr(M, 'identity_e90', e90)
    monkeypatch.setattr(M, 'identity_provenance', lambda: dict(planted=True))
    # part I's first record stands: made again only with --again, and then in full
    with pytest.raises(PermissionError, match='--again'):
        M.part_identity(log=lambda *a: None)
    with pytest.raises(ValueError):
        M.part_identity(['P3'], again=True, log=lambda *a: None)
    rec = M.part_identity(again=True, log=lambda *a: None)
    assert calls == list(F.WIRINGS) + ['e90']
    assert {n: (planted.res / n).read_bytes() for n in M.IDENTITY_FIRST} == first
    cp, jp = M.identity_again_paths(D1)
    assert cp.name == f'identity_again_{D1[:12]}.csv' and jp.exists() and cp.exists()
    assert rec['complete'] and rec['exact'] and rec['code_state']['digest'] == D1 and rec['lock_sha256'] == 'L1'
    assert rec['first_files_sha256']['identity.json'] == M._sha256_file(planted.res / 'identity.json')
    tab = pd.read_csv(cp, dtype={'code_digest': str})
    assert set(tab.code_digest) == {D1} and len(tab) == 2 * len(F.WIRINGS) + 1
    assert M.require_identity(dict(sha256='L1'))['exact']
    # made again for the same code state, exact: not simulated again
    calls.clear()
    assert M.part_identity(again=True, log=lambda *a: None)['exact'] and calls == []
    # a record that is not exact is kept under a dated name and made again
    jp.write_text(json.dumps(dict(rec, exact=False)))
    M.part_identity(again=True, log=lambda *a: None)
    assert len(calls) == len(F.WIRINGS) + 1 and len(list(planted.res.glob('identity_again_*_before_*.json'))) == 1
    # the code changing while part I is made again: nothing written
    states = iter([dict(digest=D2, files={}, olfsysm_source_sha256='x'),
                   dict(digest=D1, files={}, olfsysm_source_sha256='x')])
    monkeypatch.setattr(M, 'code_state', lambda *a, **k: next(states))
    with pytest.raises(RuntimeError, match='changed'):
        M.part_identity(again=True, log=lambda *a: None)
    assert not M.identity_again_paths(D2)[1].exists()
    assert {n: (planted.res / n).read_bytes() for n in M.IDENTITY_FIRST} == first


def test_require_identity_by_code_state(planted):
    lock = dict(sha256='L1')
    with pytest.raises(PermissionError, match='--again'):
        M.require_identity(lock)
    # a record of another digest under this one's name, another lock, not complete, not exact
    _plant_again(planted.res, digest=D1, state_digest=D2)
    with pytest.raises(PermissionError, match='another code state'):
        M.require_identity(lock)
    _plant_again(planted.res, lock='L2')
    with pytest.raises(PermissionError, match='another lock'):
        M.require_identity(lock)
    _plant_again(planted.res, complete=False)
    with pytest.raises(PermissionError, match='not complete'):
        M.require_identity(lock)
    _plant_again(planted.res, exact=False)
    with pytest.raises(RuntimeError):
        M.require_identity(lock)
    _plant_again(planted.res)
    assert M.require_identity(lock)['code_state']['digest'] == D1
    assert M.require_identity(lock, dict(digest=D1))['exact']
    with pytest.raises(PermissionError):
        M.require_identity(lock, dict(digest=D2))
    # the reads: every digest among them needs its record
    assert M.require_identity_of_reads(lock, pd.DataFrame(columns=['tag'])) == dict(exact=True, n_reads=0, digests={})
    reads = pd.DataFrame(dict(tag=['family_megamat_P3', 'family_megamat_P4'], code_digest=[D1, D1]))
    r = M.require_identity_of_reads(lock, reads)
    assert r['exact'] and r['digests'][D1]['n_reads'] == 2 and r['n_reads'] == 2
    with pytest.raises(PermissionError, match='--again'):
        M.require_identity_of_reads(lock, reads.assign(code_digest=[D1, D2]))
    with pytest.raises(PermissionError, match='without a code digest'):
        M.require_identity_of_reads(lock, reads.assign(code_digest=[D1, None]))
    with pytest.raises(PermissionError, match='without a code digest'):
        M.require_identity_of_reads(lock, reads.drop(columns='code_digest'))
    _plant_again(planted.res, digest=D2)
    assert set(M.require_identity_of_reads(lock, reads.assign(code_digest=[D1, D2]))['digests']) == {D1, D2}
    _plant_again(planted.res, digest=D2, exact=False)
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        M.require_identity_of_reads(lock, reads.assign(code_digest=[D1, D2]))


def test_read_row_records_the_code_digest(tmp_path):
    counts = pd.DataFrame({'2h': [3.0, 0.0], 'IaA': [1.0, 2.0]})
    resp = (counts >= 2).astype(float)
    sp = pd.DataFrame(dict(kc=[0, 0, 0, 0, 1, 1], odor=[0, 0, 0, 1, 1, 1], time_s=[0.1, 0.2, 0.7, 0.3, 0.4, 1.2]))
    p = dict(fixed_thr=1.0, wAPLKC_scale=2.0)
    hold = dict(params=p, params_off=dict(p, wAPLKC_scale=0.0), thr_factor=1.0, apl_factor=1.0, at_bound_thr=False,
                at_bound_apl=False, n_sims=2)
    rr = dict(hold=hold, built=types.SimpleNamespace(orn=pd.DataFrame(np.ones((2, 2)))), pulse=2.0, kws={},
              out={c: dict(spike_counts=counts, responses=resp) for c in ('on', 'off')},
              spikes={'on': sp, 'off': sp}, targets=(2, 1, 0.5, 0.25), seconds=1.0, peak_rss_gb=1.0)
    # a digest of digits only stays text through the reads' table
    digest = '0123456789' * 6 + '0123'
    ctx = M.Ctx(M.EXPERIMENT, M.SCRIPT, tmp_path, (tmp_path / 'read',), 'L1', code_digest=digest)
    pt = M.ReadPt('family-dep0.01', 'apl16', 'P3')
    row = M.read_row(pt, M.ARM_BY_NAME[pt.arm], {}, rr, 'viki', ctx)
    assert row['code_digest'] == digest and row['lock_sha256'] == 'L1' and row['bouton_tau_r'] == 1.0
    pd.DataFrame([row]).to_csv(tmp_path / 'reads_viki_viki.csv', index=False)
    t = M.reads_table(tmp_path)
    assert t.code_digest.tolist() == [digest]
    # a Ctx made before the rulings (E176's, say) records an empty digest, which the score refuses
    assert M.Ctx(M.EXPERIMENT, M.SCRIPT, tmp_path, (), 'L1').code_digest == ''


def test_reads_table_reads_floats_as_written(tmp_path):
    """The reads' table parses floats round-trip: values pandas' default parser moves (E174's apl_factor) or cuts
    (the cut parameters of unresolved_issues.md's entry) read back exactly as written, through a lane's rewrite."""
    from experiments import E136_stage_population_fit as F
    vals = dict(apl_factor=1.9100249385604073, wKCAPL_scale=0.0003545678463880957, pn_inhadd=1000.0000000000001,
                fixed_thr=62.579844479242524, code_digest='0123456789' * 6 + '0123')
    p = tmp_path / 'reads_hal_hal-1.csv'
    F._append_row(p, dict(tag='family_megamat_P3', **vals))
    F._append_row(p, dict(tag='family_apl16_P3', **vals, rate_on=0.07))
    t = M.reads_table(tmp_path).set_index('tag')
    for tag in t.index:
        assert {k: t.loc[tag, k] for k in vals} == vals


def test_write_variants_from_run_json(monkeypatch, tmp_path):
    """variants.csv takes the parameters from each read's run.json (both conditions', the coordinates, the arm's
    kwargs, pn_inhadd and pn_inhsc, the timing, the hold) and the rest from its row in the reads."""
    tag = 'calyx1000-dep0.01_megamat_M2'
    d = dict(tag=tag, reading='read', model='C2', base='calyx1000', adaptation='dep0.01',
             arm_kws=dict(bouton_ves_p=0.01, bouton_tau_r=1.0), z=dict(aplpn=0.0, kckc=0.0, inhadd=3.4606671705548937),
             params=dict(fixed_thr=62.579844479242524, wKCAPL_scale=0.0001593181717415554),
             params_off=dict(fixed_thr=62.579844479242524, wKCAPL_scale=0.00013391346085038408),
             model_kws=dict(pn_inhadd=1000.0000000000001, pn_inhsc=544.44447616846, bouton_ves_p=0.01), pulse=3.0,
             timing=dict(time_stim_end=3.0, time_end=3.25),
             hold=dict(thr_factor=1.0707941506833543, apl_factor=1.1897099121316486, target_on=2694, target_off=5811,
                       at_bound_thr=False, at_bound_apl=False, n_sims=30))
    (tmp_path / 'read').mkdir()
    (tmp_path / 'read' / f'{tag}_run.json').write_text(json.dumps(d))
    # the row as a rewrite through pandas' default parser left it: run.json's digits win, the rest is the row's
    row = dict(tag=tag, fixed_thr=62.57984447924253, wKCAPL_scale=0.0001593181717415, pn_inhadd=1000.0,
               apl_factor=1.1897099121316488, hold_n_sims=5, rate_on=0.1, max_count_off=60, host='hal', lane='hal-1',
               input_sha256='x')
    monkeypatch.setattr(M, 'reads_table', lambda root=None: pd.DataFrame([row]))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    r = M.write_variants(tmp_path).iloc[0]
    assert r.fixed_thr == 62.579844479242524 and r.wKCAPL_scale == 0.0001593181717415554
    assert r.off_wKCAPL_scale == 0.00013391346085038408 and r.pn_inhadd == 1000.0000000000001
    assert r.apl_factor == 1.1897099121316486 and r.thr_factor == 1.0707941506833543 and r.hold_n_sims == 30
    assert r.target_on == 2694 and r.z_inhadd == 3.4606671705548937 and r.bouton_ves_p == 0.01
    assert r.time_end == 3.25 and r.pulse == 3.0 and r.base == 'calyx1000' and r.kind == 'dep0.01'
    assert r.rate_on == 0.1 and r.max_count_off == 60 and r.host == 'hal' and r.input_sha256 == 'x'
    assert pd.isna(r.kc_adapt_tau) and (tmp_path / 'variants.csv').exists()


def test_check_lock_constants_on_the_committed_lock():
    lock = json.loads(M.LOCK_COPY.read_text())
    M.check_lock_constants(lock)
    assert lock['sha256'] == M._lock_sha(lock) and lock['sha256'].startswith('72943f0dbd0b')
    assert [p['id'] for p in lock['open_points']] == [p['id'] for p in M.OPEN_POINTS]


# ---------------------------------------------------------------------------
# the rulings' edits 4 to 8 (notes/E175_rulings.md, "The edits", item 9), on planted values

STAGES = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
W8 = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
T4 = ('P3', 'P4', 'M2', 'M3')
SPREADS05 = dict(stage=0.04, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.05)
# at the pulse: E136's compare's standard error is at least half the spread, and "improves" is 2 of them below
SPREADS_P = dict(stage=0.02, downstream=np.nan, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.05)


def test_is_free_read_for_a_cost():
    base = _vals([1.0] * 8, [1.0] * 8)
    ok = {w: '' for w in W8}
    # 0.030 under its base: free (one-sided), and it improves on its base by E136's compare (beside)
    r = M.is_free(_vals([0.97] * 8, [1.0] * 8), base, SPREADS_P, STAGES, ok, ok, T4)
    assert r['free'] and r['within_bar'] and r['improves_on_base'] and r['status'] == 'read'
    assert r['compare_with_base']['change'] == pytest.approx(-0.03) and r['own_flags'] == ok
    # 0.030 over: not free, and no improvement
    r = M.is_free(_vals([1.03] * 8, [1.0] * 8), base, SPREADS_P, STAGES, ok, ok, T4)
    assert not r['free'] and not r['within_bar'] and not r['improves_on_base']
    # within the bar, not an improvement
    r = M.is_free(_vals([1.015] * 8, [1.0] * 8), base, SPREADS_P, STAGES, ok, ok, T4)
    assert r['free'] and not r['improves_on_base']
    # a stage worse than its spread, a band left on a wiring its base keeps
    assert M.is_free(_vals([1.0] * 8, [1.06] * 8), base, SPREADS_P, STAGES, ok, ok, T4)['stage_worse'] == \
        ['pn_dendrite']
    r = M.is_free(_vals([1.0] * 8, [1.0] * 8), base, SPREADS_P, STAGES, dict(ok, P3='rate on'), ok, T4)
    assert r['leaves_band'] == ['P3'] and not r['free'] and r['own_flags']['P3'] == 'rate on'
    # APL16 reads on seven wirings: not read
    seven = {w: '' for w in W8[:-1]}
    for fa, fb in ((seven, ok), (ok, seven)):
        r = M.is_free(_vals([0.97] * 8, [1.0] * 8), base, SPREADS_P, STAGES, fa, fb, T4)
        assert r['status'] == M.NOT_READ and not r['bands_read'] and not r['free']
    # on another experiment's wirings
    assert M.is_free(_vals([0.97] * 8, [1.0] * 8), base, SPREADS_P, STAGES, seven, seven, T4, W8[:-1])['free']


def _late_rows(shares, counts):
    return pd.DataFrame(dict(wiring=list(W8)[:len(shares)], late_share_off=shares, max_count_off=counts))


def test_bounds_late_wiring_by_wiring():
    base = _late_rows([0.4] * 8, [200] * 8)
    r = M.bounds_late(_late_rows([0.1] * 8, [50] * 8), base, 79)
    assert r['complete'] and r['bounds'] and r['n_wirings_bound'] == 8 and not r['near_tie']
    assert r['late_share'] == pytest.approx(0.1) and r['max_count'] == 50
    # seven wirings in either arm: not complete, not read
    for a, b in ((_late_rows([0.1] * 7, [50] * 7), base), (_late_rows([0.1] * 8, [50] * 8), base.iloc[:7])):
        r = M.bounds_late(a, b, 79)
        assert not r['complete'] and r['status'] == M.NOT_READ and 'bounds' not in r
    # a largest count of 79 is not under 79
    r = M.bounds_late(_late_rows([0.1] * 8, [50] * 7 + [79]), base, 79)
    assert not r['bounds'] and not r['max_below'] and r['n_wirings_bound'] == 7 and r['near_tie']
    # under on the mean, but on 5 wirings only: a near-tie
    r = M.bounds_late(_late_rows([0.0] * 5 + [0.25] * 3, [50] * 8), base, 79)
    assert r['bounds'] and r['n_wirings_bound'] == 5 and r['near_tie']
    # not under on the mean, but on 6 wirings: a near-tie
    r = M.bounds_late(_late_rows([0.1] * 6 + [0.9] * 2, [50] * 8), base, 79)
    assert not r['bounds'] and r['n_wirings_bound'] == 6 and r['near_tie']
    # the base's share wiring by wiring
    r = M.bounds_late(_late_rows([0.1] * 8, [50] * 8), _late_rows([0.4] * 6 + [0.1] * 2, [200] * 8), 79)
    assert r['n_wirings_bound'] == 6 and r['bounds']
    # other wirings (E176's four)
    assert M.bounds_late(_late_rows([0.1] * 4, [50] * 4), base, 79, W8[:4], min_wirings=3)['complete']


def _reads(arms=None, panels=('megamat', 'apl16'), **change):
    """Planted reads_table rows, every hold exact; `change` maps a tag to the columns it changes."""
    rows = []
    for a in (arms or [x.name for x in M.ARMS]):
        for p in panels:
            for w in W8:
                tag = M.read_tag(M.ReadPt(a, p, w))
                late, mx = (0.1, 50) if '-' in a else (0.4, 200)
                row = dict(tag=tag, arm=a, panel=p, wiring=w, rate_on=0.1, rate_off=0.2, frac_on_target=0.1,
                           frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False, late_share_off=late,
                           max_count_off=mx)
                row.update(change.get(tag, {}))
                rows.append(row)
    return pd.DataFrame(rows)


def test_failed_holds():
    reads = _reads(**{'family-dep0.01_megamat_P3': dict(at_bound_thr=True),
                      'calyx1000_apl16_M2': dict(rate_on=0.101)})
    fh = M.failed_holds(reads)
    assert fh == {'family-dep0.01': {'megamat': ['P3']}, 'calyx1000': {'apl16': ['M2']}}
    assert M.failed_tags(fh) == ['calyx1000_apl16_M2', 'family-dep0.01_megamat_P3']
    # 1 % from the target fails at E136's 0.5 %, not at 2 %; read back from a CSV, a bound is text
    assert M.failed_holds(reads, tol=0.02) == {'family-dep0.01': {'megamat': ['P3']}}
    assert M.failed_holds(reads.assign(at_bound_thr=reads.at_bound_thr.astype(str)), tol=0.02) == \
        {'family-dep0.01': {'megamat': ['P3']}}
    assert M.letter_waits_of(fh) == ['calyx1000_apl16_M2']
    assert M.failed_holds(pd.DataFrame(columns=['tag'])) == {}
    # a class's status: not read until every read is on hand, then a failed hold, then read
    assert M.class_status(['a', 'b'], ['a'], []) == (M.NOT_READ, ['b'])
    assert M.class_status(['a', 'b'], ['a', 'b'], ['b']) == (M.HOLD_FAILS, ['b'])
    assert M.class_status(['a', 'b'], ['a', 'b'], ['c']) == ('read', [])


def _score_inputs(**over):
    """Planted values of the score (`classes_of`'s S): every arm at its base's values, the twins at 0.5 s equal to
    their base at the pulse, the settings under the family at the pulse by 0.03 and 0.04."""
    at = {'family': 1.0, 'calyx1000': 0.97, 'fitted': 0.96}
    mega = {a.name: _vals([at[a.base]] * 8, [1.0] * 8) for a in M.ARMS}
    S = dict(stages=STAGES, mega=mega, mega_pn=dict(mega), twins={b: _vals([at[b]] * 8, [1.0] * 8) for b in M.BASES},
             spreads05=SPREADS05, spreads=SPREADS_P, spreads_pn=SPREADS_P, guard={}, guard_pn={}, g_spreads={},
             g_spreads_pn={}, pv={}, g_pv={}, flags={a.name: {w: '' for w in W8} for a in M.ARMS},
             fall=pd.DataFrame(columns=['arm', 'wiring', 'stage']))
    S.update(over)
    return S


IVALS = {'pn_bouton': dict(lo=0.63, hi=0.73, fly_min=0.59, fly_max=0.77),
         'kc_claw': dict(lo=0.46, hi=0.58, fly_min=0.45, fly_max=0.62)}


def test_classes_and_the_letter():
    from experiments import E136_stage_population_fit as F
    K = M.classes_of(F, _score_inputs(), _reads(), IVALS, 79, True)
    c = K['classes']
    # no base moves against its twin, and both settings improve on the family: (a)
    assert K['moved_any'] is False and K['falls_stand'] is True and K['outcome'] == 'a'
    assert K['letter_pn_record'] == 'a' and K['letter_waits'] == [] and K['near_ties'] == []
    assert c['calyx1000']['fall']['improves'] and c['calyx1000']['fall_class'] == c['calyx1000']['fall']['cls']
    # an adaptation reads the pulse and the adaptation together, named so; every arm on T's four beside
    assert 'pulse_moves' not in c['family-dep0.01'] and c['family-dep0.01']['pulse_and_adaptation']['status'] == 'read'
    assert all(c[a.name]['pulse_moves_t']['min_wirings'] == 3 for a in M.ARMS)
    # "free" and "bounds the late firing" read; "gives the flies' fall" not read without its rows
    assert c['family-ceil3']['free']['free'] and c['family-ceil3']['bounds_late']['bounds']
    assert c['family-ceil3']['gives_the_fall']['status'] == M.NOT_READ
    assert K['outcomes_beside']['e'] == [a.name for a in M.ARMS if a.adaptation]
    # where the pulse moves nothing, part P reads nothing
    assert K['part_p_arms'] == [] and [x['arm'] for x in K['part_p_candidates']] == list(M.P_SETTINGS)
    # a read missing: its classes are not read, and the letter waits for it
    K = M.classes_of(F, _score_inputs(), _reads().iloc[1:], IVALS, 79, True)
    assert K['classes']['family']['pulse_moves']['status'] == M.NOT_READ and K['outcome'] is None
    assert K['classes']['family-dep0.01']['free']['status'] == M.NOT_READ
    assert K['classes']['calyx1000']['pulse_moves']['status'] == 'read'


def test_failed_holds_in_the_classes():
    from experiments import E136_stage_population_fit as F
    # an adaptation arm's failed hold: its classes that read the wiring are 'no class'; the letter stands
    reads = _reads(**{'family-dep0.01_megamat_P3': dict(at_bound_thr=True)})
    K = M.classes_of(F, _score_inputs(), reads, IVALS, 79, True)
    c = K['classes']['family-dep0.01']
    assert c['pulse_and_adaptation']['status'] == M.HOLD_FAILS and c['free']['status'] == M.HOLD_FAILS
    assert c['gives_the_fall']['status'] == M.HOLD_FAILS and c['bounds_late']['status'] == 'read'
    assert K['outcome'] == 'a' and 'family-dep0.01' not in K['outcomes_beside']['e']
    assert K['failed_holds'] == {'family-dep0.01': {'megamat': ['P3']}}
    # a base's failed hold (a response rate 1 % from its target): the letter waits and names it
    reads = _reads(**{'calyx1000_apl16_M2': dict(rate_on=0.101)})
    K = M.classes_of(F, _score_inputs(), reads, IVALS, 79, True)
    assert K['outcome'] is None and K['letter_waits'] == ['calyx1000_apl16_M2']
    assert K['classes']['calyx1000-dep0.03']['bounds_late']['status'] == M.HOLD_FAILS
    assert K['classes']['calyx1000']['fall_class'] == M.HOLD_FAILS
    assert K['classes']['calyx1000']['fall']['status'] == 'read'


def test_pulse_moves_on_t():
    twin = _vals([1.0] * 8, [1.0] * 8)
    arm = _vals([1.0] * 4 + [1.03] * 3 + [1.0], [1.0] * 8)
    r = M.pulse_moves({w: arm[w] for w in T4}, {w: twin[w] for w in T4}, SPREADS05, STAGES, min_wirings=3)
    assert r['stage']['moves'] and r['moved'] == ['stage'] and r['stage']['n'] == 4
    assert M.pulse_moves(arm, twin, SPREADS05, STAGES)['moved'] == []
    # the default is as locked (6 of 8)
    assert M.pulse_moves(_vals([1.03] * 6 + [1.0] * 2, [1.0] * 8), twin, SPREADS05, STAGES)['moved'] == ['stage']
    # in the classes: the fitted model moving on T's four only is a near-tie
    from experiments import E136_stage_population_fit as F
    S = _score_inputs()
    S['mega'] = dict(S['mega'], fitted=_vals([0.96] * 4 + [0.93] * 4, [1.0] * 8))
    K = M.classes_of(F, S, _reads(), IVALS, 79, True)
    f = K['classes']['fitted']
    assert f['pulse_moves']['moved'] == [] and f['pulse_moves_t']['moved'] == ['stage']
    assert any("for fitted differs between the eight wirings" in x for x in K['near_ties'])


def _fall_rows(arm, bouton, claw, differ=()):
    rows = []
    for s, ratios in (('pn_bouton', bouton), ('kc_claw', claw)):
        for w, r in zip(W8, ratios):
            rows.append(dict(arm=arm, wiring=w, stage=s, early=0.4, late=0.4 * r, ratio=r, n_regions_record=10,
                             n_regions_early=10, n_regions_late=9 if (w, s) in differ else 10,
                             regions_differ=(w, s) in differ))
    return pd.DataFrame(rows)


def test_gives_the_fall():
    rows = _fall_rows('family-dep0.03', [0.68] * 6 + [0.9] * 2, [0.5] * 7 + [0.6])
    r = M.gives_the_fall(rows, IVALS)
    assert r['status'] == 'read' and r['inside'] == {'pn_bouton': 6, 'kc_claw': 7} and r['gives']
    assert r['inside_range'] == {'pn_bouton': 6, 'kc_claw': 8} and r['near_tie']
    # a wiring whose windows keep different numbers of regions is not read, and counts nowhere
    rows = _fall_rows('family-dep0.03', [0.68] * 8, [0.5] * 8, differ={('P1', 'pn_bouton'), ('M3', 'pn_bouton')})
    r = M.gives_the_fall(rows, IVALS)
    assert r['not_read'] == {'pn_bouton': ['P1', 'M3'], 'kc_claw': []} and r['inside']['pn_bouton'] == 6
    assert r['ratios']['pn_bouton']['P1'] is None
    # a reading that failed is not read either
    rows.loc[(rows.wiring == 'real') & (rows.stage == 'kc_claw'), 'ratio'] = np.nan
    assert M.gives_the_fall(rows, IVALS)['not_read']['kc_claw'] == ['real']
    # the class needs the arm's eight megamat reads; it waits for E173's intervals
    assert M.gives_the_fall(rows[rows.wiring != 'M2'], IVALS)['status'] == M.NOT_READ
    assert M.gives_the_fall(rows, None)['status'] == "waits for E173's intervals"
    # under (c) E173's flies fall to 0.68 at the boutons and 0.51 at the claws: those are inside
    r = M.gives_the_fall(_fall_rows('x', [0.68] * 8, [0.51] * 8), IVALS)
    assert r['inside'] == {'pn_bouton': 8, 'kc_claw': 8} and not r['near_tie']


def test_model_fall_counts_the_regions_of_each_window(monkeypatch):
    from kcq import stage_readings as R
    run = _planted_run(windows=('early', 'late'))
    n = {None: 5, 'early': 5, 'late': 4}
    rate = {None: 0.5, 'early': 0.4, 'late': 0.2}

    def read_stage(run, stage, panel, odors, rd, fl, idx, curve=None, **k):
        w = (run.info or {}).get('window_read')
        pops = {'on': types.SimpleNamespace(responds=pd.DataFrame([[rate[w]]]))}
        return pops, {'on': 'the curve'}, {}, {'on': pd.DataFrame(np.ones((n[w], 1)))}

    monkeypatch.setattr(R, 'read_stage', read_stage)
    monkeypatch.setattr(R, 'run_panels', lambda run, stage: [('megamat', ('2h',))])
    flies = types.SimpleNamespace(get=lambda k: None)
    out = M.model_fall(run, 'kc_claw', 0, flies)
    assert out['ratio'] == pytest.approx(0.5) and out['regions_differ']
    assert (out['n_regions_record'], out['n_regions_early'], out['n_regions_late']) == (5, 5, 4)
    n['late'] = 5
    assert not M.model_fall(run, 'kc_claw', 0, flies)['regions_differ']


def test_pn_view_changes_the_pn_stage_only():
    run = _planted_run(windows=('record', 'onset'))
    v = M.window_view(run, 'record', stages=('pn',))
    assert v.conditions['on']['pn_win'].equals(run.conditions['on']['pn_record_win'])
    for k in ('bouton_win', 'claw_win', 'spike_counts', 'responses'):
        assert v.conditions['on'][k].equals(run.conditions['on'][k])
    assert M.pn_view('record') == 'pn-record' and M.parse_variant_name(M.variant_name('family', M.pn_view('onset'))) \
        == ('family', 'pn-onset')
    # the PN onset window against the twin's PN window
    a = pd.DataFrame({'2h': [1.0, 2.0]}, index=['DA1', 'DL5'])
    assert M.pn_onset_diff(a, a.iloc[::-1]) == 0.0
    assert M.pn_onset_diff(a * 1.1, a) == pytest.approx(0.1)
    assert M.pn_onset_diff(a, a.rename(index={'DL5': 'VA1v'})) == float('inf')


def test_letter_pn_record_and_its_near_tie():
    from experiments import E136_stage_population_fit as F
    S = _score_inputs()
    # over 0.5 to 3 s the family's dendrites move it against its twin, and the settings still fall below it
    S['mega_pn'] = dict(S['mega_pn'], family=_vals([1.03] * 8, [1.0] * 8))
    K = M.classes_of(F, S, _reads(), IVALS, 79, True)
    assert K['outcome'] == 'a' and K['letter_pn_record'] == 'b' and K['pn_record']['moved_any'] is True
    assert K['near_ties'] == ['the letter differs with the PN dendrites over 0.5 to 3 s (a against b)']


def test_part_p_rule():
    fam = _vals([1.0] * 8, [1.0] * 8)
    mega = dict(calyx1000=_vals([1.0] * 4 + [0.97] * 4, [1.0] * 8), fitted=_vals([0.99] * 8, [1.0] * 8))
    mega['family-dep0.01'] = _vals([0.9] * 8, [1.0] * 8)
    # nothing moved, or not read: nothing
    assert M.part_p_rule(False, mega, fam) == [] and M.part_p_rule(None, mega, fam) == []
    # a base moved: the family and the settings under it by more than the bar on T, never an adaptation arm
    assert M.part_p_rule(True, mega, fam) == ['family', 'calyx1000']
    assert M.part_p_rule(True, dict(mega, fitted=_vals([0.97] * 8, [1.0] * 8)), fam) == ['family', 'calyx1000',
                                                                                        'fitted']
    # no setting under the bar: nothing
    assert M.part_p_rule(True, dict(mega, calyx1000=_vals([0.985] * 8, [1.0] * 8)), fam) == []
    c = M.part_p_candidates(mega, fam)
    assert [x['arm'] for x in c] == ['calyx1000', 'fitted'] and c[0]['change'] == pytest.approx(-0.03)
    assert c[0]['under_bar'] and not c[1]['under_bar']
    assert M.part_p_candidates({}, fam)[0] == dict(arm='calyx1000', change=None, under_bar=None)


def test_near_ties_each_case():
    def pm(n_down, status='read', n=8):
        return dict(status=status, moved=['stage'] if n_down >= 6 else [],
                    stage=dict(n=n, n_up=0, n_down=n_down, moves=n_down >= 6))

    quiet = {b: dict(pulse_moves=pm(0), pulse_moves_t=pm(0, n=4)) for b in M.BASES}
    assert M.near_ties_of(quiet, 'a', 'a') == []
    assert M.near_ties_of(quiet, 'a', None) == [] and M.near_ties_of(quiet, None, 'b') == []
    assert len(M.near_ties_of(quiet, 'a', 'b')) == 1
    for k, want in ((4, 0), (5, 1), (6, 1), (7, 0)):
        cl = dict(quiet, calyx1000=dict(pulse_moves=pm(k), pulse_moves_t=pm(0, n=4)))
        assert len(M.near_ties_of(cl, 'a', 'a')) == want
    assert M.near_ties_of(dict(quiet, family=dict(pulse_moves=pm(5, status=M.NOT_READ))), 'a', 'a') == []
    cl = dict(quiet, fitted=dict(pulse_moves=pm(0), pulse_moves_t=dict(pm(0, n=4), moved=['stage'])))
    assert len(M.near_ties_of(cl, 'a', 'a')) == 1
    for inside, want in (({'pn_bouton': 6, 'kc_claw': 8}, 1), ({'pn_bouton': 5, 'kc_claw': 5}, 2),
                         ({'pn_bouton': 8, 'kc_claw': 4}, 0)):
        cl = dict(quiet, **{'family-dep0.01': dict(gives_the_fall=dict(status='read', inside=inside))})
        assert len(M.near_ties_of(cl, 'a', 'a')) == want
    cl = dict(quiet, **{'family-ceil3': dict(bounds_late=dict(status='read', near_tie=True, bounds=True,
                                                               n_wirings_bound=5, n_wirings=8))})
    assert M.near_ties_of(cl, 'a', 'a') == ["'bounds the late firing' for family-ceil3: True on the mean over the "
                                            "wirings, 5 of 8 wirings wiring by wiring"]


class _PlantedE136:
    """E136's module with its score functions planted (the rest, classify and compare among them, is E136's)."""

    def __init__(self, values, out):
        from experiments import E136_stage_population_fit as F
        self._real, self._values, self._out = F, values, out

    def __getattr__(self, k):
        return getattr(self._real, k)

    def require_gate(self):
        return {}

    def register_variant(self, name, loader):
        pass

    def out_dir(self):
        return self._out

    def score_megamat(self, name, stages, half='held', wirings=None, perms=False, claw_after=False, views='measure'):
        v = self._values(name)
        if v is None:
            return None
        sc = dict(stage_error=float(np.mean([x['stage'] for x in v.values()])))
        for w, x in v.items():
            sc[f'stage_error_{w}'] = x['stage']
            for s in stages:
                sc[f'{s}_error_{w}'] = x[s]
        for s in stages:
            sc[f'{s}_error'] = float(np.mean([x[s] for x in v.values()]))
        return sc

    def score_panels(self, arm, flies=None, views='measure', wirings=None):
        return pd.DataFrame()

    def apl16_rows(self, arm):
        a, _ = M.parse_variant_name(arm)
        return pd.DataFrame([dict(arm=arm, wiring=w, realism_flag='', max_count_on=30.0, max_count_off=60.0)
                             for w in W8])

    def load_read(self, pt, claw_after=False):
        return None

    def megamat_runs(self, arm, wirings, half='held', claw_after=False):
        return None


def test_the_score_end_to_end_on_planted_values(monkeypatch, tmp_path):
    from kcq import stage_readings as R
    at = {'family': 1.0, 'calyx1000': 0.97, 'fitted': 0.96}
    twin = {'family': 'family', 'F_inhadd1000': 'calyx1000', 'A1': 'fitted'}
    kernel = {'stage': 5.0}

    def values(name):
        if name.startswith('E175:'):
            arm, view = M.parse_variant_name(name)
            if view == 'kernel':
                return _vals([kernel['stage']] * 8, [kernel['stage']] * 8)
            return _vals([at[M.ARM_BY_NAME[arm].base]] * 8, [1.0] * 8)
        return _vals([at[twin[name]]] * 8, [1.0] * 8) if name in twin else None

    fake = _PlantedE136(values, tmp_path / 'e136')

    @contextlib.contextmanager
    def e136():
        yield fake

    lock = dict(sha256='L1', classes=dict(bounds_the_late_firing=dict(level=79)),
                bases={b: dict(z={}) for b in M.BASES})
    for k, v in (('e136', e136), ('out_dir', lambda: tmp_path), ('require_lock', lambda **kw: lock),
                 ('require_rulings', lambda lock=None: dict(sha256='R1')), ('reads_table', lambda root=None: _reads()),
                 ('require_identity_of_reads', lambda lock, reads: dict(exact=True, n_reads=len(reads),
                                                                         digests={'d' * 64: {}})),
                 ('stages_read', lambda F: STAGES), ('load_read_run', lambda tag, dirs=None, windows=True: None),
                 ('e173_fall_intervals', lambda path=None: IVALS),
                 ('e173_outcome', lambda path=None: dict(outcome='c', reading='planted'))):
        monkeypatch.setattr(M, k, v)
    monkeypatch.setattr(R, 'require_lock', lambda: dict(sha256='e134'))
    out = M.part_score(log=lambda *a: None)
    cl = json.loads((tmp_path / 'classes.json').read_text())
    assert cl['outcome'] == out['outcome'] == 'a' and cl['letter_pn_record'] == 'a' and cl['rulings_sha256'] == 'R1'
    assert cl['e173_outcome']['outcome'] == 'c' and cl['failed_holds'] == {} and cl['near_ties'] == []
    assert cl['twins']['fitted']['point']['found'] is False and cl['part_p_arms'] == []
    assert cl['classes']['family-dep0.01']['gives_the_fall']['status'] == M.NOT_READ
    mm = pd.read_csv(tmp_path / 'score_megamat.csv')
    assert set(mm.pn_window) == {'lab', 'record', 'onset'}
    assert set(mm[mm.pn_window != 'lab'].window) == {'record'} and set(mm[mm.window == 'kernel'].pn_window) == {'lab'}
    k = mm[(mm.window == 'kernel') & (mm.wiring != 'common')]
    assert len(k) == 9 * 3 * 8 and set(k.stage) == {5.0} and set(k.half) == {'held', 'all', 'fit'}
    assert len(mm[(mm.pn_window == 'record') & (mm.wiring != 'common')]) == 9 * 3 * 8
    # the kernel rows enter no class: another kernel reading, the same classes
    kernel['stage'] = 0.5
    M.part_score(log=lambda *a: None)
    cl2 = json.loads((tmp_path / 'classes.json').read_text())
    for key in ('classes', 'outcome', 'letter_pn_record', 'near_ties', 'part_p_arms', 'outcomes_beside'):
        assert cl2[key] == cl[key]
    assert set(pd.read_csv(tmp_path / 'score_megamat.csv').query("window == 'kernel'").stage) == {0.5}

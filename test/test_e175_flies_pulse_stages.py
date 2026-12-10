"""Tests of experiments/E175_flies_pulse_stages.py (E175, the megamat stages and the APL16 somata at the flies'
pulses, window by window) on planted values: the windows and pulses, the constants taken from E80 and E82, the arms
table and the reads' order and tags, the window-argument path of E90's `stage_units`, the chunked window means
against whole-window means on a planted simulation (and E134's reader beside), the record's substitution, the window
and kernel views of a saved run, the spike statistics and step 0's level, the lock's checks and refusals, E173's lock
check, the targets' override of E136's `read_targets`, the claims, a lane's restart exit, and the classes. No model is
built or run."""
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
    assert M.e173_fall_intervals(p) == {'pn_bouton': (0.6, 0.8), 'kc_claw': (0.4, 0.6)}
    pd.DataFrame(rows[:2]).to_csv(p, index=False)
    assert M.e173_fall_intervals(p) is None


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
    monkeypatch.setattr(M, 'require_identity', lambda lock: dict(exact=True))
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    monkeypatch.setattr(M, 'read_dirs', lambda archive=True: [tmp_path / 'read'])
    got = []
    monkeypatch.setattr(M, 'read', lambda pt, lane, ctx, z, **k: got.append(M.read_tag(pt)) or dict(tag=M.read_tag(pt)))
    monkeypatch.setattr(M, 'rss_gb', lambda: 3.0)
    assert M.part_lane('Y', 'viki', max_rss_gb=20.0, log=lambda *a: None) == 72
    assert got[0] == 'family_apl16_P3'
    got.clear()
    monkeypatch.setattr(M, 'rss_gb', lambda: 30.0)
    with pytest.raises(SystemExit) as e:
        M.part_lane('M', 'viki', reverse=True, max_rss_gb=20.0, log=lambda *a: None)
    assert e.value.code == M.EXIT_RESTART and got == ['calyx1000-ceil3_megamat_M1']
    # part P with no arm from the score reads nothing
    assert M.part_lane('P', 'viki', log=lambda *a: None) == 0


def test_require_identity(monkeypatch, tmp_path):
    monkeypatch.setattr(M, 'out_dir', lambda: tmp_path)
    lock = dict(sha256='abc')
    with pytest.raises(PermissionError):
        M.require_identity(lock)
    (tmp_path / 'identity.json').write_text(json.dumps(dict(lock_sha256='abc', complete=True, exact=False,
                                                            failed=[dict(item='on spike_counts')])))
    with pytest.raises(RuntimeError):
        M.require_identity(lock)
    (tmp_path / 'identity.json').write_text(json.dumps(dict(lock_sha256='abc', complete=True, exact=True)))
    assert M.require_identity(lock)['exact']
    with pytest.raises(PermissionError):
        M.require_identity(dict(sha256='other'))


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


def test_is_free_and_bounds_late():
    stages = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
    T = ('P3', 'P4', 'M2', 'M3')
    base = _vals([1.0] * 8, [1.0] * 8)
    spreads = dict(stage=0.04, pn_dendrite=0.05, pn_bouton=0.05, kc_claw=0.05, kc_soma=0.05)
    ok = {w: '' for w in base}
    r = M.is_free(_vals([1.015] * 8, [1.0] * 8), base, spreads, stages, ok, ok, T)
    assert r['free'] and r['within_bar'] and not r['stage_worse']
    assert not M.is_free(_vals([1.03] * 8, [1.0] * 8), base, spreads, stages, ok, ok, T)['free']
    assert not M.is_free(_vals([0.97] * 8, [1.0] * 8), base, spreads, stages, ok, ok, T)['within_bar']
    r = M.is_free(_vals([1.0] * 8, [1.06] * 8), base, spreads, stages, ok, ok, T)
    assert r['stage_worse'] == ['pn_dendrite'] and not r['free']
    r = M.is_free(_vals([1.0] * 8, [1.0] * 8), base, spreads, stages, dict(ok, P3='rate on'), ok, T)
    assert r['leaves_band'] == ['P3'] and not r['free']
    # the bands must be read for both arms
    r = M.is_free(_vals([1.015] * 8, [1.0] * 8), base, spreads, stages, {}, ok, T)
    assert not r['bands_read'] and not r['free']
    a = pd.DataFrame(dict(late_share_off=[0.10, 0.20], max_count_off=[40, 70]))
    b = pd.DataFrame(dict(late_share_off=[0.50, 0.40], max_count_off=[200, 236]))
    r = M.bounds_late(a, b, 79)
    assert r['bounds'] and r['late_share'] == pytest.approx(0.15) and r['max_count'] == 70
    assert not M.bounds_late(a.assign(max_count_off=[40, 79]), b, 79)['bounds']
    assert not M.bounds_late(a.assign(late_share_off=[0.3, 0.2]), b, 79)['bounds']
    assert M.bounds_late(a.iloc[:0], b, 79) == dict(complete=False)


def test_outcome_letters():
    assert M.outcome_letter(False, None, None) == 'z'
    assert M.outcome_letter(True, None, True) is None and M.outcome_letter(True, False, None) is None
    assert M.outcome_letter(True, False, True) == 'a' and M.outcome_letter(True, True, True) == 'b'
    assert M.outcome_letter(True, True, False) == 'c' and M.outcome_letter(True, False, False) == 'c'
    assert set(M.OUTCOMES) == set('zabcde')
